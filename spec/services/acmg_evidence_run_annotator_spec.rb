require "rails_helper"

# AcmgEvidence is unit-tested against hashes; this covers the parts only the
# annotator owns — reading inheritance off run_variants, deciding whether gnomAD
# was queried at all, writing back through the shared writer without disturbing
# other stages' fields, and publishing the fields the cascade needs.
RSpec.describe AcmgEvidenceRunAnnotator do
  let(:job) { Job.create!(job_type: :vcf_file, status: :running) }
  let(:run) do
    AnalysisRun.create!(
      job: job, assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
      annotation_provider: AnalysisRun::PROVIDER_NATIVE, study_design: AnalysisRun::TRIO,
      available_fields: %w[gnomad_exome_all gnomad_genome_all effect typeseq]
    )
  end

  def allele_at(pos)
    Allele.create!(
      assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
      chromosome_accession: "NC_000002.12", chrom_label: "chr2", pos: pos,
      end_pos: pos, ref: "C", alt: "T", variant_class: Allele::SNV,
      allele_hash: Allele.canonical_hash(
        assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
        chromosome_accession: "NC_000002.12", pos: pos, ref: "C", alt: "T"
      )
    )
  end

  # first_pass_ordinal is set because the suggester now reads only the cascade's
  # survivors — a candidate is the precondition for being assessed at all, not
  # incidental setup. See spec/services/enrichment_scope_spec.rb.
  def annotated(pos, payload, inheritance: nil)
    allele = allele_at(pos)
    RunVariant.create!(analysis_run: run, allele: allele, inheritance: inheritance,
                       first_pass_ordinal: 1)
    AlleleAnnotationWriter.new(run).merge!(allele.id => payload)
    allele
  end

  before do
    run.analysis_passes.create!(
      filter_set: FilterSet.create!(name: "acmg-spec", version: 1, definition: { "all" => [] }),
      ordinal: 1, variant_count: 1, new_variant_count: 1
    )
  end

  def payload_for(allele)
    AlleleAnnotation.find_by!(
      analysis_run_id: run.id, allele_id: allele.id, source_key: AlleleAnnotation::NATIVE_SOURCE
    ).payload
  end

  # PS2 reads two things the run holds: the family check's confirmed parents
  # (the relatedness receipt, through RunFamily) and the phenotype's fit.
  it "reads inheritance from run_variants and the family check, and turns a confirmed de novo into PS2" do
    run.update!(tool_versions: { "_relatedness" => { "status" => "complete", "family" => {
      "status" => "consistent", "relationships" => [
        { "sample" => "mum", "role" => "mother", "verdict" => "consistent" },
        { "sample" => "dad", "role" => "father", "verdict" => "consistent" }
      ] } } })
    allele = annotated(1_000, {
      "effect" => "nonsynonymous SNV", "gene_symbol" => "SCN2A", "revel_score" => 0.94,
      "phenotype_match" => { "terms" => %w[HP:0200134], "names" => [ "Epileptic encephalopathy" ], "min_genes_per_term" => 3 }
    }, inheritance: "de_novo")

    described_class.new(run).annotate!

    payload = payload_for(allele)
    expect(payload["acmg_criteria"]).to include("PS2", "PM2", "PP3", "PP4")
    expect(payload.dig("acmg_evidence", "PS2")).to include("strength" => "strong")
    expect(payload.dig("acmg_evidence", "PS2", "why")).to include("de novo", "confirmed by the family check")
    expect(payload["acmg_classification"]).to eq("pathogenic")   # 4 + 4 + 1 + 1
  end

  # The payload only carries keys a source returned, so an allele gnomAD found
  # nothing for has no gnomad_* keys at all — identical to an allele gnomAD was
  # never asked about. available_fields on the run is what separates them, and
  # getting it wrong asserts PM2 on every variant in a run with no gnomAD.
  it "treats missing frequency as rarity only when gnomAD was actually queried" do
    allele = annotated(2_000, { "effect" => "nonsynonymous SNV", "gene_symbol" => "SCN2A" })

    described_class.new(run).annotate!
    expect(payload_for(allele)["acmg_criteria"]).to include("PM2")

    run.update!(available_fields: %w[effect typeseq])
    AlleleAnnotation.where(analysis_run_id: run.id).update_all(
      payload: { "effect" => "nonsynonymous SNV", "gene_symbol" => "SCN2A" }
    )
    described_class.new(run).annotate!

    expect(payload_for(allele)["acmg_criteria"]).to be_nil
  end

  it "merges into the existing payload rather than replacing it" do
    allele = annotated(3_000, {
      "effect" => "nonsynonymous SNV", "gene_symbol" => "SCN2A", "clinvar_review_stars" => 3,
      "clinvar_germline_classification" => "Pathogenic"
    }, inheritance: "de_novo")

    described_class.new(run).annotate!

    payload = payload_for(allele)
    expect(payload["gene_symbol"]).to eq("SCN2A")
    expect(payload["clinvar_review_stars"]).to eq(3)
    expect(payload["acmg_criteria"]).to include("PP5")
  end

  it "publishes its fields so the cascade can filter on them" do
    annotated(4_000, { "effect" => "nonsynonymous SNV" }, inheritance: "de_novo")

    described_class.new(run).annotate!

    expect(run.reload.available_fields).to include(*described_class::FIELDS)
  end

  # A run of ordinary common variants should produce almost nothing. If every
  # allele came back with criteria the suggester would be noise, not a shortlist.
  it "writes nothing for alleles with no evidence either way" do
    quiet = annotated(5_000, {
      "effect" => "nonsynonymous SNV", "gnomad_genome_all" => 0.004,
      "gnomad_genome_nhomalt" => 1
    })

    receipt = described_class.new(run).annotate!

    expect(payload_for(quiet)).not_to have_key("acmg_criteria")
    expect(receipt["alleles_matched"]).to eq(0)
    expect(receipt["alleles_processed"]).to eq(1)
  end

  it "reports a classification tally and a criteria histogram on the receipt" do
    annotated(6_000, { "effect" => "nonsynonymous SNV", "phenotype_match" => nil }, inheritance: "de_novo")
    annotated(7_000, { "effect" => "nonsynonymous SNV", "gnomad_genome_all" => 0.4 })

    receipt = described_class.new(run).annotate!

    expect(receipt["classifications"]).to include("benign" => 1)
    expect(receipt["criteria"]).to include("PM2" => 1, "BA1" => 1)
    expect(receipt["criteria"]).not_to have_key("PS2")   # a phenotype that overlaps nothing earns no de novo points
    expect(receipt["frequency_evaluated"]).to be(true)
    expect(receipt["thresholds"]).to include("ba1_af" => 0.05)
  end

  it "walks every allele when there are more than one batch" do
    25.times { |n| annotated(10_000 + n, { "effect" => "nonsynonymous SNV" }, inheritance: "de_novo") }

    receipt = described_class.new(run, batch_size: 4).annotate!

    expect(receipt["alleles_processed"]).to eq(25)
    expect(receipt["alleles_matched"]).to eq(25)
  end

  it "applies a caller's thresholds instead of the defaults" do
    allele = annotated(20_000, { "effect" => "nonsynonymous SNV", "gnomad_genome_all" => 0.02 })

    described_class.new(run, thresholds: { bs1_af: 0.5 }).annotate!

    expect(payload_for(allele)["acmg_criteria"] || []).not_to include("BS1")
  end

  # An allele with no criteria is uncertain by default, which is true and says
  # nothing, so the stage walks past it without writing. It must not be counted
  # either: the run that withheld PM2 on 41 unmappable alleles reported
  # "uncertain_significance 44" beside "acmg 4 matched of 77".
  it "counts only the classifications it wrote" do
    annotated(10_000, { "effect" => "nonsynonymous SNV", "gnomad_genome_all" => 0.00001,
                        "gnomad_frequency_evaluated" => true })
    # Between the PM2 ceiling and the BS1 floor, so no criterion fires at all.
    3.times { |i| annotated(20_000 + i, { "gene_symbol" => "QUIET", "gnomad_exome_all" => 0.001 }) }

    receipt = described_class.new(run).annotate!

    expect(receipt["alleles_processed"]).to eq(4)
    expect(receipt["alleles_matched"]).to eq(1)
    expect(receipt["classifications"].values.sum).to eq(1)
  end

  # A copy-number call is scored by ClingenCnvScore, not by ACMG. Two things had to
  # follow from that beyond simply not asserting criteria.
  describe "a copy-number call in the run" do
    it "is not counted as an uncertain-significance classification" do
      # The first real CNV run reported "uncertain_significance 11" for a stage
      # that assessed nothing and wrote nothing: the tally was incremented before
      # the skip.
      annotated(100, { "cnv_kind" => "loss", "gnomad_frequency_evaluated" => true })

      receipt = described_class.new(run).annotate!

      expect(receipt["classifications"]).to be_empty
      expect(receipt["declined_copy_number"]).to eq(1)
      # A decline is written — the retraction depends on it — but writing is not
      # matching. Counting it printed "11 matched of 11" for a stage whose whole
      # output was a refusal.
      expect(receipt["alleles_matched"]).to eq(0)
    end

    it "writes why it declined rather than a classification" do
      allele = annotated(100, { "cnv_kind" => "loss" })

      described_class.new(run).annotate!
      payload = AlleleAnnotation.find_by(allele_id: allele.id, analysis_run_id: run.id,
                                         source_key: AlleleAnnotation::NATIVE_SOURCE).payload

      expect(payload).not_to have_key("acmg_classification")
      expect(payload["acmg_not_evaluated"]).to have_key("ACMG/AMP")
    end

    # The stale-evidence case, and the reason the writer grew `retract:`. A run
    # annotated before the refusal existed carries PM2 on its CNVs; re-running has
    # to remove it, not merely stop adding to it.
    it "retracts criteria a previous run asserted before the refusal existed" do
      allele = annotated(100, { "cnv_kind" => "loss" })
      AlleleAnnotationWriter.new(run).merge!(allele.id => {
        "acmg_classification" => "uncertain_significance", "acmg_criteria" => [ "PM2" ],
        "acmg_evidence" => { "PM2" => { "strength" => "supporting", "why" => "stale" } }
      })

      described_class.new(run).annotate!
      payload = AlleleAnnotation.find_by(allele_id: allele.id, analysis_run_id: run.id,
                                         source_key: AlleleAnnotation::NATIVE_SOURCE).payload

      expect(payload).not_to have_key("acmg_criteria")
      expect(payload).not_to have_key("acmg_classification")
      expect(payload["cnv_kind"]).to eq("loss")
    end
  end
end
