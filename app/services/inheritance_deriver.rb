# Stamps run_variants.inheritance for a completed run, dispatching on study_design and
# degrading honestly with the pedigree. It NEVER invents a call the data can't support:
#
#   * The no-call guard. A de novo call requires BOTH parents to be a confident hom-ref
#     (0/0 with depth+GQ above threshold). A ./. no-call — or a low-confidence hom-ref —
#     cannot prove a parent lacks the allele, so it yields de_novo_unconfirmed. This is
#     the single largest false-positive source in trio analysis, and it is guaranteed to
#     matter whenever joint_called is false (a site absent from a separately-called
#     parent VCF becomes ./. after merge, which looks like — but is not — hom-ref).
#
#   * Parent-of-origin honesty. maternal/paternal are emitted only when the OTHER parent
#     is a proven hom-ref. If that parent is a no-call, the variant is still inherited but
#     its transmitting parent is undeterminable -> "inherited", never a guessed parent.
#
#   * A duo never emits de_novo. "not_from_tested_parent" is de novo OR from the untested
#     parent; collapsing them would fabricate de novo calls.
#
# Singleton / cohort / sites_only carry no inheritance (left nil; capabilities reports
# "none"). Runs it can't reason about are left untouched rather than labelled "unknown"
# on every row.
class InheritanceDeriver
  # A parent must clear these to count as a confident hom-ref for the no-call guard.
  # Deliberately modest: GIAB-style benchmark merges rarely assert hom-ref at all, so
  # the guard's job here is mostly to catch ./. — but the thresholds still protect
  # against a shallow, low-quality 0/0 masquerading as proof of absence.
  DEFAULT_MIN_PARENT_DEPTH = 10
  DEFAULT_MIN_PARENT_GQ    = 20

  BATCH_SIZE = 5_000
  CARRIER_ZYGOSITIES = [ VariantCall::HET, VariantCall::HOM_ALT, VariantCall::HEMI ].freeze
  X_LABELS = %w[chrX X chrx x].to_set.freeze

  def initialize(run, min_parent_depth: DEFAULT_MIN_PARENT_DEPTH, min_parent_gq: DEFAULT_MIN_PARENT_GQ)
    @run = run
    @min_depth = min_parent_depth
    @min_gq = min_parent_gq
  end

  # Which samples decide a run's labels, and by which table: :family reads
  # proband, mother, father; :duo reads proband and the one parent.
  Plan = Data.define(:kind, :sample_ids)

  # A call as the truth tables read it. VariantTableIngester labels each record
  # from the values it is about to write, before any VariantCall row exists.
  Call = Struct.new(:zygosity, :depth, :genotype_quality, :reference_segment) do
    def confident_hom_ref?(min_depth:, min_gq:)
      VariantCall.confident_hom_ref?(zygosity, depth, genotype_quality, min_depth: min_depth, min_gq: min_gq,
                                     reference_segment: reference_segment || false)
    end
  end

  # The tally the ingest recorded when it labelled the run as it loaded it, or a
  # fresh derivation when it did not. What VariantIngestJob calls, so a whole-
  # genome trio is not walked a second time to write 7 million labels it already
  # has: that second pass, a reload of every call and an UPDATE of every row, was
  # 16.5 of the Han trio's 173 minutes (29 October).
  def self.ensure!(run)
    run.tool_versions.dig("_ingest", "inheritance") || new(run).derive!
  end

  # Returns a {label => count} tally of what was written (nil-label rows omitted).
  def derive!
    plan = self.plan
    return {} unless plan   # singleton / cohort / sites_only, or a family missing a sample

    stamp(sample_ids: plan.sample_ids) { |calls, chrom_label| label(plan, calls, chrom_label) }
  end

  # nil when the design carries no inheritance or the samples it needs are not
  # all there: a "trio" missing a parent cannot support full inheritance, and is
  # not faked.
  def plan
    case @run.study_design
    when AnalysisRun::TRIO, AnalysisRun::QUAD, AnalysisRun::EXTENDED_FAMILY
      ids = [ Sample::PROBAND, Sample::MOTHER, Sample::FATHER ].map { |role| role_sample(role)&.id }
      Plan.new(kind: :family, sample_ids: ids) if ids.all?
    when AnalysisRun::DUO
      proband = role_sample(Sample::PROBAND)
      parent  = @run.samples.parents.order(:ordinal).first
      Plan.new(kind: :duo, sample_ids: [ proband.id, parent.id ]) if proband && parent
    end
  end

  # The label for one allele, from {sample_id => call} (a missing sample is a
  # no-call) and the allele's contig.
  def label(plan, calls, chrom_label)
    proband, *parents = plan.sample_ids.map { |id| calls[id] }
    if plan.kind == :family
      classify_family(proband, parents[0], parents[1], chrom_label)
    else
      classify_duo(proband, parents[0])
    end
  end

  private

  # Streams run_variants (with the allele's contig for X-linked logic), pivots the
  # relevant sample calls per allele, yields them to the classifier, and bulk-updates
  # in buckets keyed by label.
  def stamp(sample_ids:)
    tally = Hash.new(0)
    # find_in_batches cursors on the primary key, so run_variants.id must be selected
    # under its own name (not aliased). alleles.chrom_label rides along for X-linked.
    scope = @run.run_variants.joins(:allele)
                .select("run_variants.id, run_variants.allele_id, alleles.chrom_label")

    scope.find_in_batches(batch_size: BATCH_SIZE) do |batch|
      allele_ids = batch.map(&:allele_id)
      calls_by_allele = load_calls(allele_ids, sample_ids)

      buckets = Hash.new { |h, k| h[k] = [] }
      batch.each do |rv|
        label = yield(calls_by_allele[rv.allele_id], rv.chrom_label)
        buckets[label] << rv.id if label
      end

      buckets.each do |label, ids|
        RunVariant.where(id: ids).update_all(inheritance: label)
        tally[label] += ids.size
      end
    end
    tally
  end

  # {allele_id => {sample_id => VariantCall}}. A missing sample_id key means no row was
  # emitted for that (sample, allele) — treated downstream as a no-call, never hom-ref.
  def load_calls(allele_ids, sample_ids)
    out = Hash.new { |h, k| h[k] = {} }
    VariantCall
      .where(analysis_run_id: @run.id, allele_id: allele_ids, sample_id: sample_ids)
      .select(:allele_id, :sample_id, :zygosity, :depth, :genotype_quality, :genotype, :format_fields)
      .each { |c| out[c.allele_id][c.sample_id] = c }
    out
  end

  # --- Truth tables ------------------------------------------------------------

  def classify_family(pro, mom, dad, chrom_label = nil)
    return nil unless carrier?(pro)   # only proband variants have an inheritance story

    # X-linked: a hemizygous proband on chrX whose mother carries the allele.
    if X_LABELS.include?(chrom_label.to_s) && zygosity(pro) == VariantCall::HEMI && carrier?(mom)
      return RunVariant::X_LINKED
    end

    mom_carries = carrier?(mom)
    dad_carries = carrier?(dad)
    mom_clear   = confident_hom_ref?(mom)
    dad_clear   = confident_hom_ref?(dad)

    # Homozygous-recessive: proband hom-alt, both parents carriers (classically het).
    return RunVariant::HOM_RECESSIVE if zygosity(pro) == VariantCall::HOM_ALT && mom_carries && dad_carries

    # Neither parent carries -> de novo, gated by the no-call guard.
    if !mom_carries && !dad_carries
      return (mom_clear && dad_clear) ? RunVariant::DE_NOVO : RunVariant::DE_NOVO_UNCONFIRMED
    end

    # Parent-of-origin, only when the OTHER parent is a proven hom-ref.
    return RunVariant::MATERNAL if mom_carries && dad_clear
    return RunVariant::PATERNAL if dad_carries && mom_clear

    # Inherited, but the non-carrying parent is a no-call (or both carry): present in a
    # parent, transmitting parent undeterminable. Honest — we do not guess.
    RunVariant::INHERITED
  end

  def classify_duo(pro, parent, *)
    return nil unless carrier?(pro)
    # Never de_novo from a duo: the allele may come from the untested parent.
    carrier?(parent) ? RunVariant::FROM_TESTED_PARENT : RunVariant::NOT_FROM_TESTED_PARENT
  end

  # --- Call helpers (nil call == no row emitted == no-call) --------------------

  def carrier?(call)
    call && CARRIER_ZYGOSITIES.include?(call.zygosity)
  end

  def confident_hom_ref?(call)
    call&.confident_hom_ref?(min_depth: @min_depth, min_gq: @min_gq) || false
  end

  def zygosity(call)
    call&.zygosity
  end

  def role_sample(role)
    @run.samples.find_by(pedigree_role: role)
  end
end
