require "rails_helper"

# The writer retracts a stage's fields on the alleles the stage *writes*. Two
# cases escape it: an allele that left the enrichment scope, and one still in
# scope that the stage now has nothing to say about, which lands in no patch at
# all. Both leave a previous run's evidence standing beside this one's.
#
# On the first run where that happened, ACMG scored 43 alleles but 114 carried
# `acmg_criteria`, and 38 of the 40 rows `variants:candidates` printed were TERT
# variants from the previous derivation, ranked above every current result.
RSpec.describe "retracting a stage's evidence from a previous derivation" do
  let(:job) { Job.create!(job_type: :vcf_file, status: :running) }
  let(:run) do
    AnalysisRun.create!(
      job: job, assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
      annotation_provider: AnalysisRun::PROVIDER_NATIVE, study_design: AnalysisRun::SINGLETON,
      available_fields: %w[gene_symbol gnomad_exome_all]
    )
  end

  # An allele that carries stale ACMG evidence from a previous derivation.
  def planted(pos, surfaced:, comp_het: nil, payload: {})
    allele = Allele.create!(
      assembly_accession: run.assembly_accession, chromosome_accession: "NC_000001.11",
      chrom_label: "chr1", pos: pos, end_pos: pos, ref: "A", alt: "G",
      variant_class: Allele::SNV,
      allele_hash: Allele.canonical_hash(
        assembly_accession: run.assembly_accession,
        chromosome_accession: "NC_000001.11", pos: pos, ref: "A", alt: "G"
      )
    )
    RunVariant.create!(analysis_run: run, allele: allele,
                       first_pass_ordinal: (1 if surfaced),
                       comp_het_group: comp_het,
                       comp_het_status: (RunVariant::COMP_HET_UNPHASED if comp_het))
    AlleleAnnotationWriter.new(run).merge!({ allele.id => {
      "gene_symbol" => "TERT", "gnomad_exome_all" => 0.00001,
      "acmg_classification" => "uncertain_significance",
      "acmg_criteria" => [ "PM2" ],
      "acmg_evidence" => { "PM2" => { "why" => "from the previous derivation" } }
    }.merge(payload) })
    allele
  end

  def payload_for(allele)
    AlleleAnnotation.find_by(allele_id: allele.id, analysis_run_id: run.id,
                             source_key: AlleleAnnotation::NATIVE_SOURCE).payload
  end

  before do
    run.analysis_passes.create!(
      filter_set: FilterSet.create!(name: "spec", version: 1, definition: { "all" => [] }),
      ordinal: 1, variant_count: 1, new_variant_count: 1
    )
  end

  it "strips the stage's fields from an allele the cascade no longer surfaces" do
    dropped = planted(100, surfaced: false)

    AcmgEvidenceRunAnnotator.new(run).annotate!

    expect(payload_for(dropped)).not_to have_key("acmg_criteria")
    expect(payload_for(dropped)).not_to have_key("acmg_classification")
  end

  # Only its own. The point of field ownership is that stages do not erase each
  # other, and an allele leaving the ACMG scope keeps what ingest and the
  # catalogs said about it.
  it "leaves another stage's fields alone" do
    dropped = planted(100, surfaced: false, payload: { "clinvar_significance" => "Pathogenic" })

    AcmgEvidenceRunAnnotator.new(run).annotate!

    expect(payload_for(dropped)["clinvar_significance"]).to eq("Pathogenic")
    expect(payload_for(dropped)["gene_symbol"]).to eq("TERT")
  end

  it "keeps the evidence on an allele still in the scope" do
    kept = planted(200, surfaced: true)

    AcmgEvidenceRunAnnotator.new(run).annotate!

    expect(payload_for(kept)).to have_key("acmg_criteria")
  end

  # A compound-het partner is in scope through its group, not its own ordinal.
  it "keeps the evidence on an unsurfaced allele whose comp-het partner was surfaced" do
    planted(300, surfaced: true, comp_het: "MUC1")
    partner = planted(400, surfaced: false, comp_het: "MUC1")

    AcmgEvidenceRunAnnotator.new(run).annotate!

    expect(payload_for(partner)).to have_key("acmg_criteria")
  end

  it "strips it once that partner stops being surfaced" do
    surfaced = planted(300, surfaced: true, comp_het: "MUC1")
    partner  = planted(400, surfaced: false, comp_het: "MUC1")
    RunVariant.find_by(allele_id: surfaced.id).update!(first_pass_ordinal: nil)

    AcmgEvidenceRunAnnotator.new(run).annotate!

    expect(payload_for(partner)).not_to have_key("acmg_criteria")
  end

  # The case that scoping the retraction to what *left* the scope cannot cover,
  # and the one that made the first attempt at this useless: the allele is still
  # a candidate, the stage assessed it and found nothing, so it is in no patch —
  # and a criterion from before the rules changed survives on a live candidate.
  it "strips a stale field from an in-scope allele the stage now finds nothing for" do
    quiet = planted(500, surfaced: true, payload: { "gnomad_exome_all" => 0.001 })

    receipt = AcmgEvidenceRunAnnotator.new(run).annotate!

    expect(receipt["alleles_matched"]).to eq(0)
    expect(payload_for(quiet)).not_to have_key("acmg_criteria")
    expect(payload_for(quiet)["gene_symbol"]).to eq("TERT")
  end

  # SCOPE=all exists to assess a run the cascade has not been run over, so it is
  # exactly the case where the no-cascade guard must NOT swallow the clearing.
  # With a cascade present the guard is satisfied either way and proves nothing.
  it "still retracts under SCOPE=all with no cascade evaluated" do
    run.analysis_passes.destroy_all
    quiet = planted(500, surfaced: false, payload: { "gnomad_exome_all" => 0.001 })
    allow(ENV).to receive(:[]).and_call_original
    allow(ENV).to receive(:[]).with("SCOPE").and_return("all")

    AcmgEvidenceRunAnnotator.new(run).annotate!

    expect(payload_for(quiet)).not_to have_key("acmg_criteria")
  end

  # A run can carry annotations from more than one source. Field ownership is
  # per-stage, and a stage owns its fields only under its own source_key.
  it "leaves another source's rows alone" do
    allele = planted(600, surfaced: false)
    other = AlleleAnnotation.create!(
      allele_id: allele.id, analysis_run: run, source_key: "tcag_annovar_v1",
      match_method: AlleleAnnotation::MATCH_EXACT_NORMALIZED,
      payload: { "acmg_criteria" => [ "PVS1" ], "acmg_classification" => "pathogenic" }
    )

    AcmgEvidenceRunAnnotator.new(run).annotate!

    expect(other.reload.payload["acmg_criteria"]).to eq([ "PVS1" ])
  end

  # The destructive ordering trap: with no cascade the predicate matches the whole
  # run, so retracting before the stage's own refusal would strip every allele and
  # then decline to write anything back.
  it "retracts nothing when no cascade has been evaluated" do
    run.analysis_passes.destroy_all
    dropped = planted(100, surfaced: false)

    expect { AcmgEvidenceRunAnnotator.new(run).annotate! }
      .to raise_error(RunAnnotator::PreflightError)
    expect(payload_for(dropped)).to have_key("acmg_criteria")
  end
end
