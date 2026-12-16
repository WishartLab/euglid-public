require "rails_helper"

# The reclassification alert: a run's candidates whose ClinVar class changed
# since the run was annotated.
RSpec.describe ClinvarChanges do
  let(:job) { Job.create!(job_type: :vcf_file, status: :completed) }
  let(:run) do
    AnalysisRun.create!(job: job, assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
                        annotation_provider: AnalysisRun::PROVIDER_NATIVE, study_design: AnalysisRun::SINGLETON,
                        available_fields: %w[clinvar_clnsig],
                        tool_versions: { "_clinvar" => { "release" => { "version" => "2026-10-25", "sha256" => "aaaaaaaaaaaa" } } })
  end

  before do
    ReferenceDataRelease.record!(source: "clinvar", version: "2026-11-15", record_count: 4, sha256: "b" * 64)
  end

  def plant(pos, was: nil, now: nil, candidate: true, gene: "KCNQ2", status: "criteria provided, multiple submitters, no conflicts")
    hash = Allele.canonical_hash(assembly_accession: run.assembly_accession, chromosome_accession: "NC_000020.11",
                                 pos: pos, ref: "C", alt: "T")
    allele = Allele.create!(assembly_accession: run.assembly_accession, chromosome_accession: "NC_000020.11",
                            chrom_label: "chr20", pos: pos, end_pos: pos, ref: "C", alt: "T", allele_hash: hash,
                            variant_class: Allele::SNV)
    RunVariant.create!(analysis_run: run, allele: allele, filter_status: "PASS",
                       first_pass_ordinal: (1 if candidate), first_pass_template: ("rare_disease" if candidate))
    AlleleAnnotation.create!(allele: allele, analysis_run: run, source_key: AlleleAnnotation::NATIVE_SOURCE,
                             match_method: AlleleAnnotation::MATCH_EXACT_NORMALIZED,
                             payload: { "gene_symbol" => gene, "clinvar_clnsig" => was, "clinvar_review_stars" => (1 if was) }.compact)
    if now
      ClinvarVariant.create!(chrom: "chr20", pos: pos, ref: "C", alt: "T", variation_id: pos, clinical_significance: now,
                             review_status: status)
    end
    allele
  end

  it "finds what moved, newly arrived or left, and names the direction" do
    vus = plant(100, was: "Uncertain_significance", now: "Likely_pathogenic")
    arrived = plant(200, now: "Benign", gene: "TTN")
    left = plant(300, was: "Likely_benign")
    reworded = plant(400, was: "Pathogenic", now: "Pathogenic/Likely_pathogenic")
    plant(500, was: "Pathogenic", now: "Pathogenic")
    plant(600, was: "Uncertain_significance", now: "Pathogenic", candidate: false)
    VariantAssessment.create!(allele: vus, analysis_run: run, classification: "vus", author_user_id: "1", asserted_at: Time.current)

    result = described_class.for(run)

    expect(result).to include("status" => "compared", "annotated_release" => "2026-10-25", "current_release" => "2026-11-15")
    by_allele = result["changes"].index_by { |change| change["allele_id"] }
    expect(by_allele.keys).to contain_exactly(vus.id, arrived.id, left.id, reworded.id)
    expect(by_allele[vus.id]).to include("kind" => "reclassified", "toward" => "pathogenic", "reviewed" => true, "gene" => "KCNQ2")
    expect(by_allele[vus.id]["was"]).to include("classification" => "Uncertain_significance", "side" => "uncertain", "stars" => 1)
    expect(by_allele[vus.id]["now"]).to include("classification" => "Likely_pathogenic", "side" => "pathogenic", "stars" => 2)
    expect(by_allele[arrived.id]).to include("kind" => "new", "toward" => "benign")
    expect(by_allele[left.id]).to include("kind" => "removed")
    expect(by_allele[reworded.id]).to include("kind" => "restated")
    expect(result["counts"]).to include("reclassified" => 1, "new" => 1, "removed" => 1, "restated" => 1, "toward_pathogenic" => 1)
  end

  it "has nothing to compare when the run read the current release" do
    plant(100, was: "Uncertain_significance", now: "Likely_pathogenic")
    run.update!(tool_versions: { "_clinvar" => { "release" => { "version" => "2026-11-15", "sha256" => "bbbbbbbbbbbb" } } })

    expect(described_class.for(run)).to include("status" => "same_release", "changes" => [])
  end

  it "says why when the run has no ClinVar annotation or the host no release" do
    run.update!(available_fields: [])
    expect(described_class.for(run)).to include("status" => "not_annotated")

    run.update!(available_fields: %w[clinvar_clnsig])
    ReferenceDataRelease.where(source: "clinvar").delete_all
    expect(described_class.for(run)).to include("status" => "no_release")
  end

  it "reads a ClinVar class's side the way a reviewer does" do
    expect(described_class.side("Conflicting_classifications_of_pathogenicity")).to eq("conflicting")
    expect(described_class.side("Benign/Likely_benign")).to eq("benign")
    expect(described_class.side("drug_response")).to eq("other")
    expect(described_class.side(nil)).to eq("absent")
  end
end
