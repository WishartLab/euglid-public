require "rails_helper"

# vaf and the info. namespace are written at ingest, so a run loaded before that
# code existed carries neither — and re-ingesting a trio to recover them costs
# hours for data already in the table.
RSpec.describe RunFieldBackfill do
  let(:run) do
    job = Job.create!(job_type: :vcf_file, status: :running)
    r = AnalysisRun.create!(
      job: job, assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
      annotation_provider: AnalysisRun::PROVIDER_NATIVE, study_design: AnalysisRun::SINGLETON,
      available_fields: %w[filter_status zygosity genotype allele_depth_alt]
    )
    r.samples.create!(name: "P", ordinal: 0, pedigree_role: Sample::PROBAND)
    r
  end
  let(:proband) { run.samples.first }

  def plant(pos:, ref_depth:, alt_depth:, multi: false, extra: {}, vaf: nil)
    hash = Allele.canonical_hash(assembly_accession: run.assembly_accession,
      chromosome_accession: "NC_000001.11", pos: pos, ref: "A", alt: "G")
    allele = Allele.create!(assembly_accession: run.assembly_accession,
      chromosome_accession: "NC_000001.11", chrom_label: "chr1", pos: pos, end_pos: pos,
      ref: "A", alt: "G", allele_hash: hash, variant_class: Allele::SNV)
    RunVariant.create!(analysis_run: run, allele: allele, multi_allelic: multi, extra: extra)
    VariantCall.create!(analysis_run: run, sample: proband, allele: allele,
      zygosity: VariantCall::HET, genotype: "0/1", vaf: vaf,
      allele_depth_ref: ref_depth, allele_depth_alt: alt_depth)
  end

  def call_at(pos)
    allele = Allele.find_by!(pos: pos)
    VariantCall.find_by!(allele_id: allele.id, analysis_run_id: run.id)
  end

  describe "vaf" do
    it "derives the ratio from the stored allele depths" do
      plant(pos: 100, ref_depth: 30, alt_depth: 10)

      expect(described_class.new(run).run!.vaf_filled).to eq(1)
      expect(call_at(100).vaf).to eq(0.25)
    end

    it "does not overwrite a vaf the ingest already wrote" do
      plant(pos: 100, ref_depth: 30, alt_depth: 10, vaf: 0.9)

      described_class.new(run).run!

      expect(call_at(100).vaf).to eq(0.9)
    end

    # The limit that makes this a backfill and not a reconstruction. A fresh
    # ingest divides by the summed AD across every ALT; the table kept only this
    # row's ALT. ref+alt alone would give 0.25 where the truth might be 0.13,
    # letting the variant clear a cut-off it should not.
    it "leaves multi-allelic rows null rather than overstating them" do
      plant(pos: 200, ref_depth: 30, alt_depth: 10, multi: true)
      result = described_class.new(run).run!

      expect(call_at(200).vaf).to be_nil
      expect(result.vaf_skipped_multiallelic).to eq(1)
    end

    it "leaves a call with no reads null rather than zero" do
      plant(pos: 300, ref_depth: 0, alt_depth: 0)

      described_class.new(run).run!

      expect(call_at(300).vaf).to be_nil
    end

    it "handles a null ref depth as zero ref reads, not as no measurement" do
      plant(pos: 400, ref_depth: nil, alt_depth: 8)

      described_class.new(run).run!

      expect(call_at(400).vaf).to eq(1.0)
    end
  end

  describe "available_fields" do
    it "publishes the INFO keys the records actually carry" do
      plant(pos: 100, ref_depth: 30, alt_depth: 10,
            extra: { "platforms" => "4", "difficultregion" => "segdup" })

      described_class.new(run).run!

      expect(run.reload.available_fields).to include("info.platforms", "info.difficultregion")
    end

    it "publishes vaf and the ref depth once they exist" do
      plant(pos: 100, ref_depth: 30, alt_depth: 10)

      described_class.new(run).run!

      expect(run.reload.available_fields).to include("vaf", "allele_depth_ref")
    end

    # A key with a canonical column already has a name; publishing both would
    # give one value two names and let a cascade disagree with itself.
    it "does not publish an INFO key that has a canonical column" do
      plant(pos: 100, ref_depth: 30, alt_depth: 10, extra: { "DP" => "60", "platforms" => "4" })

      described_class.new(run).run!

      expect(run.reload.available_fields).to include("info.platforms")
      expect(run.reload.available_fields).not_to include("info.DP")
    end

    # Availability is a claim about this run's data. Something already published
    # may have been filtered on, and this backfill has no basis for retracting it.
    it "adds without removing what was already published" do
      plant(pos: 100, ref_depth: 30, alt_depth: 10)

      described_class.new(run).run!

      expect(run.reload.available_fields).to include("filter_status", "zygosity", "genotype")
    end

    it "does not claim vaf when nothing could be derived" do
      plant(pos: 100, ref_depth: 0, alt_depth: 0)

      described_class.new(run).run!

      expect(run.reload.available_fields).not_to include("vaf")
    end
  end

  it "makes the backfilled fields immediately filterable" do
    plant(pos: 100, ref_depth: 30, alt_depth: 10, extra: { "platforms" => "4" })
    plant(pos: 200, ref_depth: 90, alt_depth: 10, extra: { "platforms" => "2" })
    described_class.new(run).run!

    result = FilterSetEvaluator.new(run, { "all" => [
      { "field" => "vaf", "op" => "gte", "value" => 0.25, "sample" => "proband" },
      { "field" => "info.platforms", "op" => "gte", "value" => 3 }
    ] }).evaluate

    expect(result).to be_evaluable
    expect(result.count).to eq(1)
  end
end
