require "rails_helper"

# The filter engine is what makes three passes over the same table cheap. Two things
# here are correctness-critical and get explicit tests:
#   * lt_or_null — a variant absent from gnomAD has NULL frequency and must SURVIVE a
#     rarity filter, not be dropped. Plain `lt` drops nulls; lt_or_null keeps them.
#   * availability — a field (or sample role) the run doesn't carry makes the whole
#     evaluation non-evaluable, never a predicate that silently matches nothing.
RSpec.describe FilterSetEvaluator do
  let(:run) do
    job = Job.create!(job_type: :vcf_file, status: :running)
    AnalysisRun.create!(
      job: job, assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
      annotation_provider: AnalysisRun::PROVIDER_NATIVE, study_design: AnalysisRun::SINGLETON,
      available_fields: %w[qual filter_status genotype_quality depth gnomad_exome_all]
    )
  end
  let!(:proband) { run.samples.create!(name: "P", ordinal: 0, pedigree_role: Sample::PROBAND) }

  # Plant an allele + its run_variant/proband-call/annotation. gnomad: :none omits the
  # annotation entirely (payload absent -> NULL frequency, the novel-variant case).
  def plant(pos:, qual: nil, filter_status: nil, gq: nil, gnomad: :none)
    hash = Allele.canonical_hash(assembly_accession: run.assembly_accession,
      chromosome_accession: "NC_000001.11", pos: pos, ref: "A", alt: "G")
    allele = Allele.create!(assembly_accession: run.assembly_accession,
      chromosome_accession: "NC_000001.11", chrom_label: "chr1", pos: pos, end_pos: pos,
      ref: "A", alt: "G", allele_hash: hash, variant_class: Allele::SNV)
    RunVariant.create!(analysis_run: run, allele: allele, qual: qual, filter_status: filter_status)
    VariantCall.create!(analysis_run: run, sample: proband, allele: allele,
      zygosity: VariantCall::HET, genotype: "0/1", genotype_quality: gq)
    unless gnomad == :none
      AlleleAnnotation.create!(allele: allele, analysis_run: run, source_key: AlleleAnnotation::NATIVE_SOURCE,
        match_method: AlleleAnnotation::MATCH_INGEST, payload: { "gnomad_exome_all" => gnomad })
    end
    allele
  end

  def evaluate(defn) = described_class.new(run, defn).evaluate
  def matched_positions(defn)
    ids = evaluate(defn).matched_ids
    RunVariant.where(id: ids).joins(:allele).order("alleles.pos").pluck("alleles.pos")
  end

  describe "lt_or_null vs lt on a column with NULLs" do
    before do
      plant(pos: 100, qual: 30)   # < 50
      plant(pos: 200, qual: 70)   # >= 50
      plant(pos: 300, qual: nil)  # NULL
    end

    it "lt drops the NULL row" do
      expect(matched_positions({ "field" => "qual", "op" => "lt", "value" => 50 })).to eq([ 100 ])
    end

    it "lt_or_null keeps the NULL row alongside the below-threshold row" do
      expect(matched_positions({ "field" => "qual", "op" => "lt_or_null", "value" => 50 })).to eq([ 100, 300 ])
    end
  end

  describe "lt_or_null on an annotation frequency (the novel-variant case)" do
    before do
      plant(pos: 100, gnomad: 0.0005)   # rare
      plant(pos: 200, gnomad: 0.2)      # common
      plant(pos: 300, gnomad: :none)    # absent from gnomAD -> NULL -> novel
    end

    it "keeps both the rare AND the gnomAD-absent variant" do
      expect(matched_positions({ "field" => "gnomad_exome_all", "op" => "lt_or_null", "value" => 0.001 }))
        .to eq([ 100, 300 ])
    end

    it "plain lt would silently discard the novel variant" do
      expect(matched_positions({ "field" => "gnomad_exome_all", "op" => "lt", "value" => 0.001 }))
        .to eq([ 100 ])
    end
  end

  # A run annotated in reference mode has its catalog fields only in the shared
  # cache, under its base snapshot (RunPayloads). The cascade must read them there,
  # whether per allele or through the one payload table PassRunner builds.
  describe "a run whose annotations are in its base snapshot" do
    let(:snapshot) { "v1:a67f145f0353cfc3aabb1d7b23fbd1a7" }
    let(:rare) { { "field" => "gnomad_exome_all", "op" => "lt_or_null", "value" => 0.001 } }

    before do
      run.update!(tool_versions: { "_annotation_base" => { "snapshot" => snapshot } })
      { 100 => 0.0005, 200 => 0.2 }.each do |pos, af|
        allele = plant(pos: pos)
        AlleleAnnotation.create!(allele: allele, analysis_run_id: nil, source_key: AlleleAnnotation::NATIVE_SOURCE,
                                 catalog_snapshot: snapshot, payload: { "gnomad_exome_all" => af })
      end
      plant(pos: 300)                          # in no catalog: novel
      overridden = plant(pos: 400, gnomad: 0.0001)
      AlleleAnnotation.create!(allele: overridden, analysis_run_id: nil, source_key: AlleleAnnotation::NATIVE_SOURCE,
                               catalog_snapshot: snapshot, payload: { "gnomad_exome_all" => 0.3 })
    end

    it "reads the base where the run has no row, and the run's own row where it has one" do
      expect(matched_positions(rare)).to eq([ 100, 300, 400 ])
    end

    it "matches the same through a payload table holding the keys the pass reads" do
      keys = described_class.payload_keys(run, rare)
      table = RunPayloads.payload_table!(run, keys)
      ids = described_class.new(run, rare, payload_table: table).evaluate.matched_ids

      expect(keys).to eq([ "gnomad_exome_all" ])
      expect(RunVariant.where(id: ids).joins(:allele).order("alleles.pos").pluck("alleles.pos")).to eq([ 100, 300, 400 ])
    ensure
      RunPayloads.drop_table(table)
    end

    it "is what PassRunner uses, and drops the table afterwards" do
      fs = FilterSet.create!(name: "rare-from-base", version: 1, definition: rare)
      PassRunner.new(run).run!([ { filter_set: fs } ], template: "test")

      surfaced = run.run_variants.where.not(first_pass_ordinal: nil).joins(:allele).order("alleles.pos").pluck("alleles.pos")
      expect(surfaced).to eq([ 100, 300, 400 ])
      leftover = ActiveRecord::Base.connection.select_values("SELECT relname FROM pg_class WHERE relname LIKE 'run_payloads_%'")
      expect(leftover).to be_empty
    end

    # The job builds one table for both cascades; each PassRunner uses it and
    # leaves it to the caller.
    it "uses a table the caller shares across cascades, and leaves it in place" do
      fs = FilterSet.create!(name: "rare-from-base-shared", version: 1, definition: rare)
      passes = [ { filter_set: fs } ]
      table = PassRunner.payload_table_for(run, passes)
      PassRunner.new(run).run!(passes, template: "test", payload_table: table)

      expect(run.run_variants.where.not(first_pass_ordinal: nil).count).to eq(3)
      # table_exists? does not see a session's temporary tables; pg_class does.
      expect(ActiveRecord::Base.connection.select_value("SELECT count(*) FROM pg_class WHERE relname = '#{table}'")).to eq(1)
    ensure
      RunPayloads.drop_table(table)
    end
  end

  describe "per-sample predicates" do
    before do
      plant(pos: 100, gq: 60)
      plant(pos: 200, gq: 10)
    end

    it "filters on the proband's genotype_quality via the sample join" do
      expect(matched_positions({ "field" => "genotype_quality", "op" => "gte", "value" => 20, "sample" => "proband" }))
        .to eq([ 100 ])
    end
  end

  describe "combinators and operators" do
    before do
      plant(pos: 100, qual: 30, filter_status: "PASS")
      plant(pos: 200, qual: 70, filter_status: "PASS")
      plant(pos: 300, qual: 90, filter_status: "LowQual")
    end

    it "all (AND)" do
      expect(matched_positions({ "all" => [
        { "field" => "filter_status", "op" => "eq", "value" => "PASS" },
        { "field" => "qual", "op" => "gt", "value" => 50 }
      ] })).to eq([ 200 ])
    end

    it "any (OR)" do
      expect(matched_positions({ "any" => [
        { "field" => "qual", "op" => "lt", "value" => 50 },
        { "field" => "filter_status", "op" => "eq", "value" => "LowQual" }
      ] })).to eq([ 100, 300 ])
    end

    it "not" do
      expect(matched_positions({ "not" => { "field" => "filter_status", "op" => "eq", "value" => "PASS" } }))
        .to eq([ 300 ])
    end

    it "in / between / present" do
      expect(matched_positions({ "field" => "filter_status", "op" => "in", "value" => %w[PASS LowQual] }))
        .to eq([ 100, 200, 300 ])
      expect(matched_positions({ "field" => "qual", "op" => "between", "value" => [ 60, 95 ] }))
        .to eq([ 200, 300 ])
      expect(matched_positions({ "field" => "qual", "op" => "present" }))
        .to eq([ 100, 200, 300 ])
    end
  end

  describe "availability — never a silent zero" do
    before { plant(pos: 100, qual: 30) }

    it "reports an unmapped/absent field as unavailable, matched_ids nil" do
      result = evaluate({ "field" => "vqslod", "op" => "lt", "value" => 3 })  # not in available_fields
      expect(result).not_to be_evaluable
      expect(result.matched_ids).to be_nil
      expect(result.unavailable).to eq([ "field:vqslod" ])
    end

    it "reports a sample role the run lacks as unavailable" do
      result = evaluate({ "field" => "genotype_quality", "op" => "gte", "value" => 20, "sample" => "mother" })
      expect(result).not_to be_evaluable
      expect(result.unavailable).to eq([ "sample_role:mother" ])
    end

    it "collects every missing field across the tree" do
      result = evaluate({ "all" => [
        { "field" => "vqslod", "op" => "lt", "value" => 3 },
        { "field" => "gnomad_genome_all", "op" => "lt_or_null", "value" => 0.01 },
        { "field" => "qual", "op" => "present" }
      ] })
      expect(result.unavailable).to contain_exactly("field:vqslod", "field:gnomad_genome_all")
    end
  end

  # The one derived field whose NULL is not always an answer. InheritanceDeriver
  # dispatches on study_design and leaves a singleton untouched on purpose, so
  # every row's inheritance is NULL because nothing ever asked — the third state,
  # not a value. Treated as available it compiles to a predicate matching nothing,
  # and a published cascade that cannot be applied reports zero candidates instead
  # of saying it cannot be applied.
  describe "inheritance, which only exists where the deriver ran" do
    let(:de_novo) do
      { "field" => "inheritance", "op" => "in", "value" => [ RunVariant::DE_NOVO ] }
    end

    def run_designed(design)
      job = Job.create!(job_type: :vcf_file, status: :running)
      AnalysisRun.create!(job: job, assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
        annotation_provider: AnalysisRun::PROVIDER_NATIVE, study_design: design,
        available_fields: %w[qual])
    end

    it "reports it unavailable on a singleton rather than matching nothing" do
      result = described_class.new(run_designed(AnalysisRun::SINGLETON), de_novo).evaluate

      expect(result).not_to be_evaluable
      expect(result.unavailable).to eq([ "field:inheritance" ])
    end

    it "evaluates on a trio, where the deriver stamped every row it could" do
      expect(described_class.new(run_designed(AnalysisRun::TRIO), de_novo).evaluate)
        .to be_evaluable
    end

    # A duo carries real labels — from_tested_parent / not_from_tested_parent — so
    # the field is genuinely there. What a duo cannot support is a *de novo*
    # hypothesis, and that is the cascade's problem to state, not the field's.
    it "evaluates on a duo, which the deriver does stamp" do
      expect(described_class.new(run_designed(AnalysisRun::DUO), de_novo).evaluate)
        .to be_evaluable
    end

    it "reports it unavailable on a cohort and on a sites-only run" do
      [ AnalysisRun::COHORT, AnalysisRun::SITES_ONLY ].each do |design|
        result = described_class.new(run_designed(design), de_novo).evaluate
        expect(result.unavailable).to eq([ "field:inheritance" ]), design
      end
    end
  end

  # jsonb is schemaless and its values come from the submitted file, so nothing
  # guarantees the key a filter names holds a number. Postgres raises on the first
  # row that does not, and it may evaluate the cast on rows the other AND-terms
  # would have excluded — so one text value in one INFO key took the whole cascade
  # down with a 500 rather than failing that one predicate.
  describe "a jsonb key that does not hold a number" do
    def plant_info(pos:, platforms:)
      hash = Allele.canonical_hash(assembly_accession: run.assembly_accession,
        chromosome_accession: "NC_000001.11", pos: pos, ref: "A", alt: "G")
      allele = Allele.create!(assembly_accession: run.assembly_accession,
        chromosome_accession: "NC_000001.11", chrom_label: "chr1", pos: pos,
        end_pos: pos, ref: "A", alt: "G", allele_hash: hash, variant_class: Allele::SNV)
      RunVariant.create!(analysis_run: run, allele: allele, extra: { "platforms" => platforms })
      VariantCall.create!(analysis_run: run, sample: proband, allele: allele,
        zygosity: VariantCall::HET, genotype: "0/1")
      pos
    end

    before do
      run.update!(available_fields: run.available_fields + [ "info.platforms" ])
      plant_info(pos: 100, platforms: "4")
      plant_info(pos: 200, platforms: "2")
      plant_info(pos: 300, platforms: "Illumina,PacBio")   # the row that raised
      plant_info(pos: 400, platforms: ".")                 # VCF's missing value
    end

    it "matches the numeric rows and does not raise on the text ones" do
      expect(matched_positions({ "field" => "info.platforms", "op" => "gte", "value" => 3 }))
        .to eq([ 100 ])
    end

    it "reads an unparseable value as unknown under lt_or_null, not as excluded" do
      # The conservative direction for a rarity filter: a value that cannot be
      # read is not evidence the variant is common, so it stays up for review.
      expect(matched_positions({ "field" => "info.platforms", "op" => "lt_or_null", "value" => 3 }))
        .to eq([ 200, 300, 400 ])
    end

    it "still compares as text where the operator is not numeric" do
      expect(matched_positions({ "field" => "info.platforms", "op" => "eq", "value" => "Illumina,PacBio" }))
        .to eq([ 300 ])
    end

    it "accepts the scientific notation a VCF float is written in" do
      plant_info(pos: 500, platforms: "1.5e-8")

      expect(matched_positions({ "field" => "info.platforms", "op" => "lt", "value" => 0.001 }))
        .to eq([ 500 ])
    end

    it "accepts a value padded with spaces, as the bare cast already did" do
      plant_info(pos: 600, platforms: " 7 ")

      expect(matched_positions({ "field" => "info.platforms", "op" => "gte", "value" => 3 }))
        .to eq([ 100, 600 ])
    end
  end
end
