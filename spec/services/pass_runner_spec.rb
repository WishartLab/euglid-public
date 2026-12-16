require "rails_helper"

# The pass runner is what makes a cascade a cascade: passes stack, the EARLIEST pass
# to surface a variant owns it, and a pass the run cannot evaluate is recorded as
# "not evaluated" rather than as zero matches.
#
# That last distinction is the whole point of available_fields. Reporting "0
# candidates" for a column the file never carried reads as "we looked and found
# nothing" — the opposite of what happened.
RSpec.describe PassRunner do
  let(:run) do
    job = Job.create!(job_type: :vcf_file, status: :running)
    AnalysisRun.create!(
      job: job, assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
      annotation_provider: AnalysisRun::PROVIDER_NATIVE,
      study_design: AnalysisRun::SINGLETON,
      available_fields: %w[qual filter_status]
    )
  end

  def plant(pos:, qual:)
    hash = Allele.canonical_hash(assembly_accession: run.assembly_accession,
      chromosome_accession: "NC_000001.11", pos: pos, ref: "A", alt: "G")
    allele = Allele.create!(assembly_accession: run.assembly_accession,
      chromosome_accession: "NC_000001.11", chrom_label: "chr1", pos: pos, end_pos: pos,
      ref: "A", alt: "G", allele_hash: hash, variant_class: Allele::SNV)
    RunVariant.create!(analysis_run: run, allele: allele, qual: qual)
  end

  def filter_set(name, definition)
    FilterSet.create!(name: name, version: 1, definition: definition)
  end

  def qual_at_least(n) = { "field" => "qual", "op" => "gte", "value" => n }

  # Which pass claimed the variant at this position (nil = surfaced by none).
  def ordinal_at(pos)
    run.run_variants.joins(:allele).where(alleles: { pos: pos }).first.first_pass_ordinal
  end

  let(:strict)  { filter_set("strict",  qual_at_least(90)) }
  let(:relaxed) { filter_set("relaxed", qual_at_least(50)) }
  let(:cascade) { [ { filter_set: strict, label: "Strict" }, { filter_set: relaxed, label: "Relaxed" } ] }

  before do
    plant(pos: 100, qual: 95)   # matches strict AND relaxed
    plant(pos: 200, qual: 60)   # matches relaxed only
    plant(pos: 300, qual: 10)   # matches neither
  end

  describe "stacking" do
    it "stamps each variant with the earliest pass that surfaced it" do
      described_class.new(run).run!(cascade)

      expect(ordinal_at(100)).to eq(1)
      expect(ordinal_at(200)).to eq(2)
      expect(ordinal_at(300)).to be_nil
    end

    it "counts total matched and newly surfaced separately" do
      passes = described_class.new(run).run!(cascade)

      # Relaxed matches both 100 and 200, but only 200 is new to it.
      expect(passes[0]).to have_attributes(ordinal: 1, variant_count: 1, new_variant_count: 1)
      expect(passes[1]).to have_attributes(ordinal: 2, variant_count: 2, new_variant_count: 1)
    end

    it "labels a pass from its filter set when no label is given" do
      pass = described_class.new(run).run!([ { filter_set: strict } ]).first
      expect(pass.label).to eq("strict")
    end
  end

  describe "a pass the run cannot evaluate" do
    let(:missing) { filter_set("needs_vqslod", { "field" => "vqslod", "op" => "gt", "value" => 10 }) }

    it "records it as not evaluated with the missing field, never as zero matches" do
      pass = described_class.new(run).run!([ { filter_set: missing } ]).first

      expect(pass.variant_count).to be_nil
      expect(pass.new_variant_count).to be_nil
      expect(pass.unavailable_fields).to eq([ "field:vqslod" ])
    end

    it "claims no variants" do
      described_class.new(run).run!([ { filter_set: missing } ])
      expect(run.run_variants.surfaced).to be_empty
    end

    it "does not shift the ordinals of the passes around it" do
      passes = described_class.new(run).run!(
        [ { filter_set: strict }, { filter_set: missing }, { filter_set: relaxed } ]
      )

      expect(passes.map(&:ordinal)).to eq([ 1, 2, 3 ])
      expect(passes[1].variant_count).to be_nil
      # The evaluable third pass still surfaces its own variant under its own ordinal.
      expect(ordinal_at(200)).to eq(3)
    end
  end

  describe "re-running" do
    it "is idempotent — prior pass state is reset, not accumulated" do
      runner = described_class.new(run)
      2.times { runner.run!(cascade) }

      expect(run.analysis_passes.reload.map(&:ordinal)).to eq([ 1, 2 ])
      expect(ordinal_at(100)).to eq(1)
      expect(ordinal_at(200)).to eq(2)
    end

    it "releases a variant a narrower cascade no longer surfaces" do
      described_class.new(run).run!(cascade)
      expect(ordinal_at(200)).to eq(2)

      described_class.new(run).run!([ { filter_set: strict } ])
      expect(ordinal_at(200)).to be_nil
    end
  end

  # A copy-number submission needs the CNV cascade and an SNV cascade over the
  # same rows, so "pass 1" names two different things and each pass and each
  # stamped variant records which cascade it came from.
  describe "two cascades over one run" do
    let(:cnv_only) { filter_set("cnv_only", qual_at_least(55)) }

    def template_at(pos)
      run.run_variants.joins(:allele).where(alleles: { pos: pos }).first.first_pass_template
    end

    it "keeps both cascades' passes, which one unique index could not" do
      described_class.new(run).run!(cascade, template: "rare_disease")
      described_class.new(run).run!([ { filter_set: cnv_only } ], template: "cnv")

      expect(run.analysis_passes.reload.pluck(:template, :ordinal))
        .to contain_exactly([ "rare_disease", 1 ], [ "rare_disease", 2 ], [ "cnv", 1 ])
    end

    # The reason reset! is scoped. Clearing the whole run would un-surface every
    # SNV candidate the moment the CNV cascade ran, and `enrichment_candidates`
    # reads exactly that column — so the next evidence stage would find nothing to
    # enrich and report it as a real answer.
    it "does not blank the other cascade's badges when one is re-run" do
      described_class.new(run).run!(cascade, template: "rare_disease")
      expect(ordinal_at(100)).to eq(1)

      described_class.new(run).run!([ { filter_set: cnv_only } ], template: "cnv")

      expect(ordinal_at(100)).to eq(1)
      expect(template_at(100)).to eq("rare_disease")
      expect(run.run_variants.surfaced.count).to eq(2)
    end

    it "re-running one cascade releases only its own claims" do
      described_class.new(run).run!(cascade, template: "rare_disease")
      described_class.new(run).run!([ { filter_set: cnv_only } ], template: "cnv")
      # 200 (qual 60) was claimed by rare_disease pass 2 first, so it keeps it.
      expect([ ordinal_at(200), template_at(200) ]).to eq([ 2, "rare_disease" ])

      described_class.new(run).run!([ { filter_set: strict } ], template: "rare_disease")

      expect(ordinal_at(200)).to be_nil            # released by its own cascade
      expect(ordinal_at(100)).to eq(1)             # still claimed
      expect(run.analysis_passes.reload.where(template: "cnv").count).to eq(1)
    end

    it "stamps the template beside the ordinal, so a badge is unambiguous" do
      described_class.new(run).run!([ { filter_set: cnv_only } ], template: "cnv")

      expect(template_at(100)).to eq("cnv")
      expect(ordinal_at(100)).to eq(1)
    end

    it "defaults to the default cascade, so existing callers are unchanged" do
      described_class.new(run).run!(cascade)

      expect(run.analysis_passes.reload.pluck(:template).uniq).to eq([ FilterTemplates::DEFAULT ])
    end
  end

  # F13. The stamping used to pluck every matching id into Ruby and hand it back
  # as an `IN (...)` list. On the reference trio that is a few thousand ids and
  # invisible; on a relaxed pass over 5.3M rows it is a multi-million-element
  # array and an `IN` list to match, with nothing bounding either.
  #
  # Asserted on the SQL rather than on a timing, because the failure is a
  # regression in shape and not in speed: an `IN` list of two ids passes any
  # benchmark a small fixture can run.
  describe "the matched set stays in Postgres" do
    def sql_for(&block)
      statements = []
      subscriber = ActiveSupport::Notifications.subscribe("sql.active_record") do |*, payload|
        statements << payload[:sql]
      end
      block.call
      statements
    ensure
      ActiveSupport::Notifications.unsubscribe(subscriber)
    end

    it "updates through a subquery rather than an id list" do
      pass = [ { filter_set: filter_set("all", qual_at_least(1)), label: "All" } ]

      statements = sql_for { described_class.new(run).run!(pass) }
      # Not `reset!`'s update, which clears the column for the whole cascade —
      # the stamping one, recognisable by only touching unclaimed variants.
      update = statements.find do |s|
        s.start_with?("UPDATE") && s.include?(%q{"first_pass_ordinal" IS NULL})
      end

      expect(update).to include("SELECT DISTINCT")
      # The shape that regressed: ids materialised and sent back as literals.
      expect(update).not_to match(/IN \(\d+(, ?\d+)*\)/)
    end

    it "never plucks the matching ids at all" do
      pass = [ { filter_set: filter_set("all", qual_at_least(1)), label: "All" } ]

      statements = sql_for { described_class.new(run).run!(pass) }
      selects = statements.select { |s| s.start_with?("SELECT") }

      # A COUNT, and no bare id projection: the pass runner asks how many and
      # then updates, and never asks which.
      expect(selects).to include(a_string_matching(/COUNT/))
      expect(selects).not_to include(
        a_string_matching(/\ASELECT DISTINCT "?run_variants"?\."?id"? FROM/)
      )
    end
  end
end
