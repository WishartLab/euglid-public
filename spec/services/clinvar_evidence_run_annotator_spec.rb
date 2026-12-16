require "rails_helper"

# The stage exists to answer one question the aggregate cannot: how much is a
# ClinVar label worth? These guard the two things that make the answer wrong —
# summarising submissions that ClinVar itself does not count, and calling a
# disagreement a conflict when it is not one.
RSpec.describe ClinvarEvidenceRunAnnotator do
  let(:run) do
    job = Job.create!(job_type: :vcf_file, status: :running)
    AnalysisRun.create!(
      job: job, assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
      annotation_provider: AnalysisRun::PROVIDER_NATIVE, study_design: AnalysisRun::SINGLETON
    )
  end

  def plant_allele(pos:, variation_id:, candidate: true)
    hash = Allele.canonical_hash(
      assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
      chromosome_accession: "NC_000001.11", pos: pos, ref: "A", alt: "G"
    )
    allele = Allele.create!(
      assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
      chromosome_accession: "NC_000001.11", chrom_label: "chr1", pos: pos,
      end_pos: pos, ref: "A", alt: "G", variant_class: Allele::SNV, allele_hash: hash
    )
    RunVariant.create!(analysis_run: run, allele: allele,
                       first_pass_ordinal: candidate ? 1 : nil)
    AlleleAnnotationWriter.new(run).merge!(allele.id => { "clinvar_variation_id" => variation_id })
    allele
  end

  def submission(variation_id, classification, method: "clinical testing",
                 review_status: "criteria provided, single submitter",
                 contributes: "yes", last_evaluated: nil, key: SecureRandom.hex(4))
    ReferenceEvidenceRecord.create!(
      source: "clinvar_submission", record_key: key, variation_id: variation_id,
      classification: classification,
      payload: { "method" => method, "review_status" => review_status,
                 "contributes" => contributes, "last_evaluated" => last_evaluated }.compact
    )
  end

  def citation(variation_id, id, source: "PubMed")
    ReferenceEvidenceRecord.create!(
      source: "clinvar_citation", record_key: "#{variation_id}-#{id}",
      variation_id: variation_id, payload: { "source" => source, "id" => id.to_s }
    )
  end

  def seed_cascade!
    run.analysis_passes.create!(
      filter_set: FilterSet.create!(name: "t", version: 1, definition: { "all" => [] }),
      ordinal: 1, variant_count: 1, new_variant_count: 1
    )
  end

  def payload_for(allele)
    run.allele_annotations.find_by!(allele_id: allele.id,
                                    source_key: AlleleAnnotation::NATIVE_SOURCE).payload
  end

  describe "the submission summary" do
    it "tallies classification, review status and method, and keeps the latest evaluation" do
      seed_cascade!
      allele = plant_allele(pos: 100, variation_id: 12345)
      submission(12345, "Pathogenic", last_evaluated: "2019-03-04")
      submission(12345, "Pathogenic", last_evaluated: "2024-11-02")
      submission(12345, "Likely pathogenic", method: "curation", last_evaluated: "2021-06-01")
      citation(12345, 20613862)

      described_class.new(run).annotate!
      payload = payload_for(allele)

      expect(payload["clinvar_submission_count"]).to eq(3)
      expect(payload["clinvar_submissions"]).to include(
        "total" => 3, "contributing" => 3,
        "classifications" => { "Pathogenic" => 2, "Likely pathogenic" => 1 },
        "methods" => { "clinical testing" => 2, "curation" => 1 },
        "last_evaluated" => "2024-11-02"
      )
    end

    # ClinVar marks some submissions as not counting toward the aggregate. They are
    # part of the record and part of the total, but summarising them into the tally
    # would report agreement ClinVar does not claim.
    it "excludes non-contributing submissions from the tallies but not from the total" do
      seed_cascade!
      allele = plant_allele(pos: 100, variation_id: 900)
      submission(900, "Pathogenic")
      submission(900, "Benign", contributes: "no")

      described_class.new(run).annotate!
      summary = payload_for(allele)["clinvar_submissions"]

      expect(summary["total"]).to eq(2)
      expect(summary["contributing"]).to eq(1)
      expect(summary["classifications"]).to eq({ "Pathogenic" => 1 })
      expect(summary["conflict"]).to eq("none")
    end

    it "writes a summary rather than the rows" do
      seed_cascade!
      allele = plant_allele(pos: 100, variation_id: 700)
      30.times { submission(700, "Uncertain significance") }

      described_class.new(run).annotate!
      summary = payload_for(allele)["clinvar_submissions"]

      expect(summary["total"]).to eq(30)
      expect(summary["classifications"]).to eq({ "Uncertain significance" => 30 })
      # The point of the stage: 30 rows collapse to one tally, not 30 payload entries.
      expect(summary.values.none? { |value| value.is_a?(Array) }).to be(true)
    end
  end

  describe "conflict, derived rather than loaded" do
    def conflict_for(variation_id, classifications)
      seed_cascade!
      allele = plant_allele(pos: 100, variation_id: variation_id)
      classifications.each { |name| submission(variation_id, name) }
      described_class.new(run).annotate!
      payload_for(allele)["clinvar_submission_conflict"]
    end

    it "is none when every contributing submission sits in one clinical grouping" do
      expect(conflict_for(1, [ "Benign", "Likely benign", "Benign" ])).to eq("none")
    end

    # This is the case the 1.8 GB pairwise file would call a rank difference of 1
    # and report as no conflict. Benign versus Likely benign changes no decision.
    it "is none across Pathogenic and Likely pathogenic" do
      expect(conflict_for(2, [ "Pathogenic", "Likely pathogenic" ])).to eq("none")
    end

    it "is minor when submissions span an adjacent grouping" do
      expect(conflict_for(3, [ "Likely benign", "Uncertain significance" ])).to eq("minor")
    end

    it "is medically significant when they span pathogenic and benign" do
      expect(conflict_for(4, [ "Pathogenic", "Likely benign" ])).to eq("medically_significant")
    end

    # Absent, not "none". A variation whose only submissions are drug-response calls
    # has not been agreed upon; it has not been assessed on this axis at all.
    it "is absent when nothing classifiable contributed" do
      expect(conflict_for(5, [ "drug response", "risk factor" ])).to be_nil
    end
  end

  describe "citations" do
    it "reports the true count but stores a bounded list" do
      seed_cascade!
      allele = plant_allele(pos: 100, variation_id: 17662)
      (described_class::CITATION_LIMIT + 25).times { |i| citation(17662, 1_000_000 + i) }

      described_class.new(run).annotate!
      payload = payload_for(allele)

      expect(payload["clinvar_citation_count"]).to eq(described_class::CITATION_LIMIT + 25)
      expect(payload["clinvar_citations"].size).to eq(described_class::CITATION_LIMIT)
      expect(payload["clinvar_citations"].first).to eq("PubMed:1000000")
    end
  end

  describe "scope and preflight" do
    it "enriches only the alleles the cascade surfaced" do
      seed_cascade!
      candidate = plant_allele(pos: 100, variation_id: 11)
      bystander = plant_allele(pos: 200, variation_id: 22, candidate: false)
      submission(11, "Pathogenic")
      submission(22, "Pathogenic")

      described_class.new(run).annotate!

      expect(payload_for(candidate)).to have_key("clinvar_submissions")
      expect(payload_for(bystander)).not_to have_key("clinvar_submissions")
    end

    it "refuses before any cascade has been evaluated" do
      plant_allele(pos: 100, variation_id: 11)
      submission(11, "Pathogenic")
      citation(11, 1)

      expect { described_class.new(run).annotate! }
        .to raise_error(RunAnnotator::PreflightError, /no filter cascade/)
    end

    # A skip the orchestrator can name beats a stage that writes nothing and reports
    # success — the sources are an opt-in load, so their absence is expected.
    it "refuses when the submission sources have not been loaded" do
      seed_cascade!
      plant_allele(pos: 100, variation_id: 11)

      expect { described_class.new(run).annotate! }
        .to raise_error(RunAnnotator::PreflightError, /not loaded.*SOURCES=clinvar/m)
    end

    # The two sources are one opt-in but independent. Publishing citation fields on
    # a host that never loaded citations would make `clinvar_citation_count IS NULL`
    # look like "no papers" instead of "never asked".
    it "publishes only the fields the loaded sources can fill" do
      seed_cascade!
      allele = plant_allele(pos: 100, variation_id: 11)
      submission(11, "Pathogenic")

      described_class.new(run).annotate!

      expect(run.reload.available_fields).to include(*described_class::SUBMISSION_FIELDS)
      expect(run.available_fields).not_to include(*described_class::CITATION_FIELDS)
      expect(payload_for(allele)).to have_key("clinvar_submissions")
    end

    it "runs on citations alone when submissions were not loaded" do
      seed_cascade!
      allele = plant_allele(pos: 100, variation_id: 11)
      citation(11, 20613862)

      described_class.new(run).annotate!

      expect(payload_for(allele)["clinvar_citations"]).to eq([ "PubMed:20613862" ])
      expect(run.reload.available_fields).not_to include(*described_class::SUBMISSION_FIELDS)
    end

    it "publishes its fields so a filter can tell absent from unqueried" do
      seed_cascade!
      plant_allele(pos: 100, variation_id: 11)
      submission(11, "Pathogenic")
      citation(11, 1)

      described_class.new(run).annotate!

      expect(run.reload.available_fields).to include(*described_class::FIELDS)
    end

    it "leaves alleles with no ClinVar record alone" do
      seed_cascade!
      hash = Allele.canonical_hash(
        assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
        chromosome_accession: "NC_000001.11", pos: 300, ref: "A", alt: "G"
      )
      allele = Allele.create!(
        assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
        chromosome_accession: "NC_000001.11", chrom_label: "chr1", pos: 300,
        end_pos: 300, ref: "A", alt: "G", variant_class: Allele::SNV, allele_hash: hash
      )
      RunVariant.create!(analysis_run: run, allele: allele, first_pass_ordinal: 1)
      AlleleAnnotationWriter.new(run).merge!(allele.id => { "gene_symbol" => "SCN2A" })
      submission(11, "Pathogenic")
      citation(11, 1)

      receipt = described_class.new(run).annotate!

      expect(receipt["alleles_matched"]).to eq(0)
      expect(payload_for(allele)).not_to have_key("clinvar_submissions")
    end
  end
end
