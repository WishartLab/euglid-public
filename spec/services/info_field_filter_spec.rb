require "rails_helper"

# A caller's own INFO vocabulary, made filterable.
#
# This exists because of GIAB. Its VCFs carry no GATK annotations at all — no QD,
# MQ, FS or VQSLOD — because they are an arbitrated merge across sequencing
# platforms rather than one caller's output. What they carry instead is arguably
# better evidence: `platforms` counts how many independent technologies agreed,
# and `difficultregion` names the repeat class a variant sits in. Both were being
# parsed into run_variants.extra from the beginning and neither had a name a
# filter could use, so the reference trio had no quality predicate at all.
RSpec.describe "INFO field filtering", type: :service do
  let(:run) do
    job = Job.create!(job_type: :vcf_file, status: :running)
    AnalysisRun.create!(
      job: job, assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
      annotation_provider: AnalysisRun::PROVIDER_NATIVE, study_design: AnalysisRun::SINGLETON,
      available_fields: %w[filter_status info.platforms info.callsets
                           info.difficultregion info.callable info.arbitrated]
    )
  end

  def plant(pos:, extra: {})
    hash = Allele.canonical_hash(assembly_accession: run.assembly_accession,
      chromosome_accession: "NC_000001.11", pos: pos, ref: "A", alt: "G")
    allele = Allele.create!(assembly_accession: run.assembly_accession,
      chromosome_accession: "NC_000001.11", chrom_label: "chr1", pos: pos, end_pos: pos,
      ref: "A", alt: "G", allele_hash: hash, variant_class: Allele::SNV)
    RunVariant.create!(analysis_run: run, allele: allele, filter_status: "PASS", extra: extra)
    allele
  end

  def evaluate(defn) = FilterSetEvaluator.new(run, defn).evaluate
  def positions(defn)
    RunVariant.where(id: evaluate(defn).matched_ids)
              .joins(:allele).order("alleles.pos").pluck("alleles.pos")
  end

  before do
    plant(pos: 100, extra: { "platforms" => "4", "callsets" => "6",
                             "callable" => "CS_HiSeqPE300xGATK_callable" })
    plant(pos: 200, extra: { "platforms" => "2", "callsets" => "3",
                             "difficultregion" => "AllTandemRepeats,SimpleRepeat" })
    plant(pos: 300, extra: { "platforms" => "5", "callsets" => "8",
                             "difficultregion" => "segdup", "arbitrated" => true })
    plant(pos: 400, extra: {})
  end

  it "compares a numeric INFO value" do
    expect(positions({ "field" => "info.platforms", "op" => "gte", "value" => 3 }))
      .to eq([ 100, 300 ])
  end

  it "treats a key the record does not carry as NULL, not zero" do
    # pos 400 has no platforms key at all. A `gte` must drop it; lt_or_null keeps it.
    expect(positions({ "field" => "info.platforms", "op" => "gte", "value" => 0 }))
      .to eq([ 100, 200, 300 ])
    expect(positions({ "field" => "info.platforms", "op" => "lt_or_null", "value" => 3 }))
      .to eq([ 200, 400 ])
  end

  it "tests presence for a field whose meaning is whether it is there" do
    expect(positions({ "field" => "info.difficultregion", "op" => "absent" }))
      .to eq([ 100, 400 ])
    expect(positions({ "field" => "info.difficultregion", "op" => "present" }))
      .to eq([ 200, 300 ])
  end

  it "reads a bare INFO flag" do
    expect(positions({ "field" => "info.arbitrated", "op" => "present" })).to eq([ 300 ])
  end

  describe "contains, on a delimited list" do
    it "matches one item of a comma-joined list" do
      expect(positions({ "field" => "info.difficultregion", "op" => "contains",
                         "value" => "SimpleRepeat" })).to eq([ 200 ])
    end

    it "matches a semicolon-joined list too" do
      plant(pos: 500, extra: { "difficultregion" => "segdup;SimpleRepeat" })

      expect(positions({ "field" => "info.difficultregion", "op" => "contains",
                         "value" => "SimpleRepeat" })).to eq([ 200, 500 ])
    end

    # The whole reason this is not a LIKE. A substring match would fire on both of
    # these, and "in a simple repeat" is a different claim from "in a region whose
    # name happens to contain those letters".
    it "does not match a substring of a neighbouring item" do
      plant(pos: 600, extra: { "difficultregion" => "NotSimpleRepeatish" })
      plant(pos: 700, extra: { "difficultregion" => "SimpleRepeatExtended" })

      expect(positions({ "field" => "info.difficultregion", "op" => "contains",
                         "value" => "SimpleRepeat" })).to eq([ 200 ])
    end

    it "matches a single-item list with no separator at all" do
      expect(positions({ "field" => "info.difficultregion", "op" => "contains",
                         "value" => "segdup" })).to eq([ 300 ])
    end

    it "treats a value with regex metacharacters literally" do
      plant(pos: 800, extra: { "difficultregion" => "a.c" })

      expect(positions({ "field" => "info.difficultregion", "op" => "contains",
                         "value" => "a.c" })).to eq([ 800 ])
      expect(positions({ "field" => "info.difficultregion", "op" => "contains",
                         "value" => "abc" })).to eq([])
    end

    it "negates with not_contains" do
      expect(positions({ "field" => "info.difficultregion", "op" => "not_contains",
                         "value" => "SimpleRepeat" })).to eq([ 300 ])
    end
  end

  it "composes into a quality predicate the reference trio can actually use" do
    defn = { "all" => [
      { "field" => "info.platforms",      "op" => "gte",    "value" => 3 },
      { "field" => "info.difficultregion", "op" => "absent" }
    ] }

    expect(positions(defn)).to eq([ 100 ])
  end

  it "reports an INFO key the run's header never declared" do
    result = evaluate({ "field" => "info.VQSLOD", "op" => "gt", "value" => 10 })

    expect(result).not_to be_evaluable
    expect(result.unavailable).to include("field:info.VQSLOD")
    expect(result.matched_ids).to be_nil
  end
end
