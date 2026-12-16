class Api::Internal::JobsController < Api::Internal::BaseController
  before_action :set_job

  # PATCH /api/internal/jobs/:job_id/progress
  # Called by the FastAPI bioservice to stream progress into the Rails Job row.
  # During a gated FASTA submission this also carries the running A/C/T/G scan
  # counts (~every 2s) that JobStatusPage renders live.
  def progress
    # A scan emit already in flight when the user cancelled — or a straggler
    # arriving after the job finished — must not resurrect the row or roll
    # current_step/progress backwards from a terminal state.
    return render json: progress_json if terminal?

    updates = {}
    updates[:progress]     = params[:progress].to_i if params.key?(:progress)
    updates[:current_step] = params[:current_step] if params.key?(:current_step)
    updates[:scan_stats]   = permitted_scan_stats  if params[:scan_stats].present?
    if params[:reference_details].present?
      updates[:reference_details] = (@job.reference_details || {}).merge(permitted_reference_details)
    end
    # A comparison reports progress only once the host's worker has started
    # it, so it no longer waits in the queue.
    updates[:comparison_queue_ahead] = nil if @job.comparison_queue_ahead
    updates[:updated_at]   = Time.current

    if updates.any?
      @job.update!(updates)
    end

    render json: progress_json
  end

  private

  # Keys the bioservice may write into the jobs.scan_stats jsonb column. An
  # allowlist rather than permit!: the shared secret authenticates the caller but
  # doesn't bound what a bug on the other side can write, and this endpoint is
  # hit twice a second per active scan.
  SCAN_STAT_KEYS = %i[
    sequence_length adenine_count cytosine_count thymine_count guanine_count
    contig_count bytes_read bytes_total complete
  ].freeze

  def permitted_scan_stats
    params.require(:scan_stats).permit(*SCAN_STAT_KEYS).to_h
  end

  def permitted_reference_details
    details = params.require(:reference_details).permit(:sequence_length, chromosome_names: []).to_h
    # The aligned reference FASTA's length replaces the catalogue's summary
    # length, which can leave organelles out; anything but a positive count is dropped.
    length = Integer(details["sequence_length"], exception: false) if details.key?("sequence_length")
    details.delete("sequence_length")
    details["sequence_length"] = length if length&.positive?
    details
  end

  def terminal?
    @job.status.in?(%w[completed failed cancelled]) ||
      @job.precheck_state == Job::PRECHECK_DECLINED
  end

  def progress_json
    {
      job_id: @job.job_id,
      progress: @job.progress,
      current_step: @job.current_step,
      status: @job.status,
      # Lets the bioservice notice a cancellation and abandon a long scan early.
      precheck_state: @job.precheck_state
    }
  end

  def set_job
    @job = Job.find_by(job_id: params[:job_id])
    return if @job

    render json: { error: "job not found" }, status: :not_found
  end
end
