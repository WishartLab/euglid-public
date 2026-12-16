# Selects the reference a browser FASTA submission is compared against.
#
# The bioservice has scanned the upload and ranked every registered reference:
# by DNA k-mer containment, or by proteome containment when no reference
# reaches 90% estimated identity (the protein tier). Rails takes the
# highest-ranked candidate whose reference is still complete and queues its
# comparison straight away. The user is not asked: they would almost always
# keep the top match, so asking only delayed the comparison.
#
# The ranked list is stored on the job all the same. Downstream readers take
# the selected candidate's figures from it: the minimap2 preset
# (ReferenceComparisonJob#preset_for), the weak-match flag
# (ReferenceGenomeSummary), and the status and results pages' match band.
class ReferenceSelection
  # Keys mirrored from the bioservice's ScanStats. Anything else the bioservice
  # sends is dropped rather than stored, so a schema change on that side can't
  # silently start writing unbounded jsonb into every job row.
  SCAN_STAT_KEYS = %w[
    sequence_length adenine_count cytosine_count thymine_count guanine_count
    contig_count bytes_read bytes_total complete
  ].freeze

  CANDIDATE_KEYS = %w[
    rank accession score above_threshold estimated_ani genome_name common_name sequence_length
    query_containment reference_containment shared_hashes query_hashes reference_hashes
    ani_ci_low ani_ci_high tied_candidates score_gap_to_next
    ranked_by protein_containment protein_shared_hashes protein_reference_hashes likely_shared_rank likely_shared_taxon
  ].freeze

  # The states a job can be selected from: still matching, or parked on the
  # confirmation gate this replaced (SelectParkedReferencesJob).
  SELECTABLE_STATES = [ Job::PRECHECK_SCANNING, Job::PRECHECK_AWAITING ].freeze

  # Build a one-element candidate list from a plain reference-match result.
  #
  # Covers version skew: an older bioservice ignores `precheck` and answers with
  # an ordinary match. It carries no ANI estimate, so the comparison falls back
  # to the preset for an unlabelled candidate.
  def self.from_match(job, result)
    result = result || {}
    new(job, result.merge(
      "candidates" => [ {
        "rank" => 1,
        "accession" => result["accession"],
        "score" => result["similarity_score"] || 0.0,
        "above_threshold" => true
      } ]
    ))
  end

  def initialize(job, result)
    @job    = job
    @result = result || {}
  end

  def select!
    candidates = normalized_candidates
    return fail!("Reference matching returned no candidates.") if candidates.empty?

    chosen = first_available(candidates)
    return fail!("None of the matched references is available any more. Please submit the genome again.") unless chosen

    # Claim the job before writing anything. The state is in the WHERE clause,
    # so a submission cancelled while it was being matched (precheck_state
    # "declined") is left alone, and two selections of one job start a single
    # comparison.
    claimed = Job.where(id: @job.id, precheck_state: SELECTABLE_STATES)
                 .update_all(precheck_state: Job::PRECHECK_AUTO_SELECTED, updated_at: Time.current)
    @job.reload
    return @job if claimed.zero?

    if chosen["accession"] != candidates.first["accession"]
      Rails.logger.warn("Job #{@job.job_id}: top candidate #{candidates.first['accession']} is no longer " \
                        "available; selected #{chosen['accession']} instead")
    end

    # Written before the comparison is queued: its preset is read from the
    # selected candidate's ANI estimate.
    @job.update!(match_candidates: candidates, scan_stats: normalized_scan_stats || @job.scan_stats)
    JobResultFinalizer.apply_reference_match!(
      @job, accession: chosen["accession"], similarity_score: chosen["score"],
      step: "Selected the closest reference — preparing comparison"
    )
    @job
  end

  private

  # `rake genomes:delete` or a reference rebuild can leave a ranked reference
  # without a complete row; ReferenceComparisonJob would then fail. The next
  # candidate is the best one that can actually be compared.
  def first_available(candidates)
    complete = Genome.where(accession_number: candidates.map { |c| c["accession"] }, status: "complete")
                     .pluck(:accession_number).to_set
    candidates.find { |c| complete.include?(c["accession"]) }
  end

  # Conditional for the same reason as the claim: a submission cancelled
  # meanwhile stays cancelled.
  def fail!(message)
    now = Time.current
    Job.where(id: @job.id, precheck_state: SELECTABLE_STATES)
       .update_all(status: "failed", error_message: message, completed_at: now, updated_at: now)
    @job.reload
  end

  def normalized_candidates
    Array(@result["candidates"])
      .map { |c| c.to_h.slice(*CANDIDATE_KEYS) }
      .select { |c| c["accession"].present? }
  end

  def normalized_scan_stats
    stats = @result["scan_stats"]
    return nil if stats.blank?

    stats.to_h.slice(*SCAN_STAT_KEYS)
  end
end
