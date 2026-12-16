require "rails_helper"

# ClingenCnvScore is unit-tested against hashes; this covers what only the
# annotator owns — refusing to score a run the CNV catalogs never touched, leaving
# sequence variants alone, reading inheritance off run_variants, and publishing
# the fields without disturbing other stages'.
RSpec.describe ClingenCnvRunAnnotator do
  let(:job) { Job.create!(job_type: :vcf_file, status: :running) }
  let(:run) do
    AnalysisRun.create!(
      job: job, assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
      annotation_provider: AnalysisRun::PROVIDER_NATIVE, study_design: AnalysisRun::TRIO,
      available_fields: %w[cnv_kind cnv_gene_count gnomad_exome_all]
    )
  end

  def annotated(pos, payload, inheritance: nil, variant_class: Allele::DEL)
    allele = Allele.create!(
      assembly_accession: run.assembly_accession, chromosome_accession: "NC_000002.12",
      chrom_label: "chr2", pos: pos, end_pos: pos + 99_999, ref: "N", alt: "<DEL>",
      variant_class: variant_class,
      allele_hash: Allele.canonical_hash(
        assembly_accession: run.assembly_accession, chromosome_accession: "NC_000002.12",
        pos: pos, ref: "N", alt: "<DEL>"
      )
    )
    RunVariant.create!(analysis_run: run, allele: allele, inheritance: inheritance,
                       first_pass_ordinal: 1)
    AlleleAnnotationWriter.new(run).merge!(allele.id => payload)
    allele
  end

  def payload_for(allele)
    AlleleAnnotation.find_by(allele_id: allele.id, analysis_run_id: run.id,
                             source_key: AlleleAnnotation::NATIVE_SOURCE).payload
  end

  before do
    run.analysis_passes.create!(
      filter_set: FilterSet.create!(name: "cnv-spec", version: 1, definition: { "all" => [] }),
      ordinal: 1, variant_count: 1, new_variant_count: 1
    )
  end

  # The trap this guard exists for. With no cnv_kind on any allele, every payload
  # looks like a CNV nobody could find anything about, and section 1B — "contains
  # no genes", worth -0.60 — would be asserted on every allele in the run on
  # evidence never gathered. Refusing is the only honest option.
  describe "a run the CNV catalogs never touched" do
    let(:run) do
      AnalysisRun.create!(
        job: job, assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
        annotation_provider: AnalysisRun::PROVIDER_NATIVE, study_design: AnalysisRun::TRIO,
        available_fields: %w[gnomad_exome_all gene_symbol]
      )
    end

    it "refuses to score rather than scoring on absent evidence" do
      annotated(100_000, { "gene_symbol" => "SCN2A" })

      expect { described_class.new(run).annotate! }
        .to raise_error(RunAnnotator::PreflightError, /cnv_kind/)
    end

    # PreflightError is the class LocalRunAnnotation records as skipped, so the
    # refusal costs the stages after it nothing.
    it "is recorded as skipped, not failed, by the orchestrator" do
      annotated(100_000, { "gene_symbol" => "SCN2A" })

      outcome = LocalRunAnnotation.new(run, stages: [ "cnv_score" ]).run!.first

      expect(outcome.status).to eq("skipped")
      expect(outcome.reason).to match(/structural source/)
    end
  end

  describe "what it scores" do
    it "writes a score and a classification for a copy-number call" do
      cnv = annotated(100_000, {
        "cnv_kind" => "loss", "cnv_length" => 100_000, "cnv_gene_count" => 40
      })

      described_class.new(run).annotate!

      expect(payload_for(cnv)["cnv_score"]).to eq(0.90)
      expect(payload_for(cnv)["cnv_classification"]).to eq("likely_pathogenic")
    end

    # A run is mostly SNVs. Having no ClinGen CNV score is different from having
    # one of zero, and writing five keys onto every SNV would say the second.
    it "leaves a sequence variant untouched" do
      snv = annotated(200_000, { "gene_symbol" => "SCN2A", "gnomad_exome_all" => 0.1 },
                      variant_class: Allele::SNV)

      described_class.new(run).annotate!

      expect(payload_for(snv).keys).not_to include("cnv_score", "cnv_classification")
      expect(payload_for(snv)["gene_symbol"]).to eq("SCN2A")
    end

    it "reads inheritance off run_variants rather than the payload" do
      cnv = annotated(100_000, { "cnv_kind" => "loss", "cnv_gene_count" => 1 },
                      inheritance: RunVariant::DE_NOVO)

      described_class.new(run).annotate!

      expect(payload_for(cnv)["cnv_score_sections"]).to have_key("5A")
      expect(payload_for(cnv)["cnv_score"]).to eq(0.15)
    end

    it "weighs an inherited call by the run's own parent's affected status" do
      run.samples.create!(name: "MUM", ordinal: run.samples.count, pedigree_role: Sample::MOTHER, affected: false)
      cnv = annotated(100_000, { "cnv_kind" => "loss", "cnv_gene_count" => 1 },
                      inheritance: RunVariant::MATERNAL)

      described_class.new(run).annotate!

      expect(payload_for(cnv)["cnv_score_sections"]).to have_key("5C")
      expect(payload_for(cnv)["cnv_score"]).to eq(-0.15)
    end

    it "merges into the payload without disturbing another stage's fields" do
      cnv = annotated(100_000, {
        "cnv_kind" => "loss", "cnv_gene_count" => 1, "gnomad_exome_all" => 0.002
      })

      described_class.new(run).annotate!

      expect(payload_for(cnv)["gnomad_exome_all"]).to eq(0.002)
      expect(payload_for(cnv)["cnv_classification"]).to be_present
    end
  end

  describe "the receipt and the fields" do
    before do
      annotated(100_000, { "cnv_kind" => "loss", "cnv_gene_count" => 40 })
      annotated(300_000, { "cnv_kind" => "gain", "cnv_gene_count" => 1 })
      annotated(500_000, { "gene_symbol" => "X" }, variant_class: Allele::SNV)
    end

    it "publishes its fields so a CNV pass can evaluate rather than report NOT EVALUATED" do
      described_class.new(run).annotate!

      expect(run.reload.available_fields).to include(*described_class::FIELDS)
    end

    it "counts what it scored, not what it walked past" do
      receipt = described_class.new(run).annotate!

      expect(receipt["alleles_processed"]).to eq(3)
      expect(receipt["alleles_matched"]).to eq(2)
      expect(receipt["classifications"])
        .to eq({ "likely_pathogenic" => 1, "uncertain_significance" => 1 })
    end

    # A reader of the run's provenance should be able to see that section 4 was
    # never machine-scored without opening an allele.
    it "names the sections it never scored" do
      receipt = described_class.new(run).annotate!

      expect(receipt["human_sections"]).to include("4")
      expect(receipt["match_method"]).to eq(AlleleAnnotation::MATCH_RECIPROCAL_OVERLAP)
    end
  end

  it "is a stage the orchestrator runs" do
    expect(LocalRunAnnotation::STAGES["cnv_score"]).to eq(described_class)
    expect(LocalRunAnnotation::DEFAULT_STAGES).to include("cnv_score")
  end
end
