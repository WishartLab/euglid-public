require "rails_helper"

# The stage that turns the submitter's terms into a per-allele fact both
# suggesters can read (F9/E3).
#
# Its receipt matters as much as its output. Most runs will carry no phenotype,
# and a stage that quietly did nothing on those would leave PP4 and ClinGen
# section 5 reporting un-evaluated with no trace of why.
RSpec.describe PhenotypeMatchRunAnnotator do
  let(:job) { Job.create!(job_type: :vcf_file, status: :running) }
  let(:run) do
    AnalysisRun.create!(job: job, assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
                        annotation_provider: AnalysisRun::PROVIDER_NATIVE,
                        study_design: AnalysisRun::SINGLETON,
                        phenotype_terms: %w[HP:0001250])
  end

  def plant(pos, payload)
    hash = Allele.canonical_hash(assembly_accession: run.assembly_accession,
                                 chromosome_accession: "NC_000001.11", pos: pos, ref: "A", alt: "G")
    allele = Allele.create!(assembly_accession: run.assembly_accession,
                            chromosome_accession: "NC_000001.11", chrom_label: "chr1", pos: pos,
                            end_pos: pos, ref: "A", alt: "G", allele_hash: hash,
                            variant_class: Allele::SNV)
    RunVariant.create!(analysis_run: run, allele: allele, first_pass_ordinal: 1)
    AlleleAnnotationWriter.new(run).merge!(allele.id => payload)
    allele
  end

  before do
    run.analysis_passes.create!(
      filter_set: FilterSet.create!(name: "t", version: 1, definition: { "all" => [] }),
      ordinal: 1, variant_count: 2, new_variant_count: 2
    )
    ReferenceTerm.create!(ontology: "HP", term_id: "HP:0001250", name: "Seizure", payload: {})
    ReferenceTerm.create!(ontology: "HP", term_id: "HP:0011097", name: "Epileptic spasms",
                          payload: { "is_a" => [ "HP:0001250 ! Seizure" ] })
    ReferenceEvidenceRecord.create!(source: "hpo_gene_phenotype", record_key: "STXBP1:HP:0011097",
                                    gene_symbol: "STXBP1", phenotype_id: "HP:0011097")
  end

  def payload_for(allele)
    AlleleAnnotation.find_by!(allele_id: allele.id, analysis_run_id: run.id,
                              source_key: AlleleAnnotation::NATIVE_SOURCE).payload
  end

  it "writes a match for a gene the phenotype reaches" do
    hit = plant(100, "gene_symbol" => "STXBP1")

    described_class.new(run).annotate!

    expect(payload_for(hit)["phenotype_match"]).to include(
      "terms" => %w[HP:0011097], "names" => [ "Epileptic spasms" ], "min_genes_per_term" => 1
    )
  end

  # Present-and-null, not absent. An allele whose gene was checked and did not
  # overlap is a finding; PP4 reports it differently from one nobody checked, and
  # it can only do that if the key is there.
  it "writes null for a gene the phenotype was checked against and missed" do
    miss = plant(200, "gene_symbol" => "COL1A1")

    described_class.new(run).annotate!

    payload = payload_for(miss)
    expect(payload).to have_key("phenotype_match")
    expect(payload["phenotype_match"]).to be_nil
  end

  # A CNV never gets a gene-evidence summary, which is why this is its own stage
  # rather than a branch of that one.
  it "matches a copy-number call on any gene it spans" do
    cnv = plant(300, "cnv_kind" => "loss", "cnv_gene_symbols" => "NOPE1,STXBP1,NOPE2")

    described_class.new(run).annotate!

    expect(payload_for(cnv)["phenotype_match"]).not_to be_nil
  end

  # An inversion's genes are AnnotSV's (StructuralRunAnnotator, which runs first).
  it "matches an insertion, inversion or breakend on the genes AnnotSV put it in" do
    inversion = plant(300, "annotsv_sv_type" => "INV", "sv_gene_symbols" => "NOPE1;STXBP1")

    described_class.new(run).annotate!

    expect(payload_for(inversion)["phenotype_match"]).not_to be_nil
  end

  it "publishes the field so the cascade can name it" do
    plant(100, "gene_symbol" => "STXBP1")

    described_class.new(run).annotate!

    expect(run.reload.available_fields).to include("phenotype_match")
  end

  # The closure size is the first thing to look at when a match count surprises
  # someone — 8 seeds expanding to 552 terms is why a gene nobody typed a term for
  # comes back matching.
  it "records the seeds and the closure they expanded to" do
    plant(100, "gene_symbol" => "STXBP1")

    receipt = described_class.new(run).annotate!

    expect(receipt["seed_terms"]).to eq(%w[HP:0001250])
    expect(receipt["terms_in_closure"]).to eq(2)
    expect(receipt["alleles_matched"]).to eq(1)
  end

  describe "a run with no phenotype" do
    # The common case, and it must be visible. LocalRunAnnotation turns this into
    # a skip receipt naming the reason, which is what a reader sees instead of a
    # stage that silently did nothing.
    it "refuses with a reason a submitter can act on" do
      run.update!(phenotype_terms: [])
      plant(100, "gene_symbol" => "STXBP1")

      expect { described_class.new(run).annotate! }
        .to raise_error(RunAnnotator::PreflightError, /carries no phenotype terms/)
    end

    it "names the rake task that fixes it" do
      run.update!(phenotype_terms: [])

      expect { described_class.new(run).annotate! }
        .to raise_error(RunAnnotator::PreflightError, /rake variants:phenotype/)
    end
  end

  it "refuses when the gene-phenotype annotations were never loaded" do
    ReferenceEvidenceRecord.where(source: "hpo_gene_phenotype").delete_all

    expect { described_class.new(run).annotate! }
      .to raise_error(RunAnnotator::PreflightError, /load_knowledge/)
  end
end
