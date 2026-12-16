require "rails_helper"

# The run's strong candidates, which the evidence panel's "Is this the cause?"
# names under "nothing else explains it".
RSpec.describe LeadingCandidates do
  let(:job) { Job.create!(job_type: :vcf_file, status: :completed) }
  let(:run) do
    AnalysisRun.create!(job: job, assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
                        annotation_provider: AnalysisRun::PROVIDER_NATIVE, study_design: AnalysisRun::TRIO)
  end

  def plant(pos, payload, surfaced: true, comp_het_group: nil)
    hash = Allele.canonical_hash(assembly_accession: run.assembly_accession, chromosome_accession: "NC_000001.11",
                                 pos: pos, ref: "A", alt: "G")
    allele = Allele.create!(assembly_accession: run.assembly_accession, chromosome_accession: "NC_000001.11",
                            chrom_label: "chr1", pos: pos, end_pos: pos, ref: "A", alt: "G", allele_hash: hash,
                            variant_class: Allele::SNV)
    RunVariant.create!(analysis_run: run, allele: allele, first_pass_ordinal: surfaced ? 1 : nil,
                       first_pass_template: FilterTemplates::DEFAULT, comp_het_group: comp_het_group)
    AlleleAnnotation.create!(allele: allele, analysis_run: run, source_key: AlleleAnnotation::NATIVE_SOURCE, payload: payload)
    allele
  end

  let(:reviewer) { User.create!(email: "r@example.test", password: "correct-horse-battery-staple", reviewer: true) }

  def assess(allele, classification)
    VariantAssessment.create!(analysis_run: run, allele: allele, classification: classification, criteria: [],
                              author_user_id: reviewer.id, asserted_at: Time.current, rationale: "spec")
  end

  it "lists what is suggested or reviewed pathogenic, or counted towards Exomiser's top genes, best-ranked first" do
    suggested = plant(100, { "gene_symbol" => "SCN1A", "acmg_classification" => "likely_pathogenic" })
    ranked = plant(200, { "gene_symbol" => "TTN", "acmg_classification" => "uncertain_significance",
                          "exomiser_rank" => 3, "exomiser_contributing" => true })
    plant(300, { "gene_symbol" => "MUC6", "acmg_classification" => "uncertain_significance",
                 "exomiser_rank" => 3, "exomiser_contributing" => false })
    plant(400, { "gene_symbol" => "OR4F5", "acmg_classification" => "uncertain_significance", "exomiser_rank" => 40,
                 "exomiser_contributing" => true })
    reviewed = plant(500, { "gene_symbol" => "COL4A1", "acmg_classification" => "uncertain_significance" })
    assess(reviewed, VariantAssessment::PATHOGENIC)
    plant(600, { "gene_symbol" => "BRCA2", "acmg_classification" => "pathogenic" }, surfaced: false)

    result = described_class.for(run)

    expect(result[:candidates].map { |c| c[:allele_id] }).to eq([ ranked.id, suggested.id, reviewed.id ])
    expect(result[:candidates].first).to include(gene: "TTN", exomiser_rank: 3, suggested: "uncertain_significance")
    expect(result[:candidates].last).to include(gene: "COL4A1", reviewed: "pathogenic")
    expect(result).to include(total: 3, exomiser_top: 10)
  end

  it "leaves out a variant a reviewer called benign, whatever the suggestion said" do
    dismissed = plant(100, { "gene_symbol" => "SCN1A", "acmg_classification" => "pathogenic" })
    assess(dismissed, VariantAssessment::LIKELY_BENIGN)

    expect(described_class.for(run)[:candidates]).to be_empty
  end

  it "leaves out a likely artifact unless a reviewer called it pathogenic" do
    plant(100, { "gene_symbol" => "SCN1A", "acmg_classification" => "pathogenic", "call_verdict" => "likely_artifact" })
    checked = plant(200, { "gene_symbol" => "KCNQ2", "acmg_classification" => "likely_pathogenic",
                           "call_verdict" => "check_reads" })
    confirmed = plant(300, { "gene_symbol" => "STXBP1", "acmg_classification" => "pathogenic",
                             "call_verdict" => "likely_artifact" })
    assess(confirmed, VariantAssessment::PATHOGENIC)

    expect(described_class.for(run)[:candidates].map { |c| c[:allele_id] }).to contain_exactly(checked.id, confirmed.id)
  end

  it "names a copy-number call's genes and keeps its compound-het group" do
    plant(100, { "cnv_gene_symbols" => %w[NRXN1 ASTN2 PAX5 MSH2], "cnv_classification" => "pathogenic" }, comp_het_group: "g1")

    candidate = described_class.for(run)[:candidates].sole

    expect(candidate).to include(gene: "NRXN1, ASTN2, PAX5", comp_het_group: "g1", suggested: "pathogenic")
  end
end
