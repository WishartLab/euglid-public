# Reference bases for the read view, in the build the reviewer's reads are
# aligned to (ReadReference). Scoped to a run the reader may open, like the
# rest of the run's API; the reads themselves never reach the server.
class Api::ReadReferencesController < Api::BaseController
  # GET /api/analysis_runs/:id/reads/reference?build=GRCh38&contig=chr20&start=1&stop=100
  #   -> { build, contig, start, stop, length, bases }
  # Without start and stop, only the contig's length: how the browser checks
  # that a file's contigs are this build's.
  def show
    run = AnalysisRun.find_by(id: params[:id])
    return render_not_found("Analysis run") unless run && authorized_for_job?(run.job)

    protect_job_response!
    build = params[:build].presence || "GRCh38"
    contig = params[:contig].to_s
    length = ReadReference.length(build: build, contig: contig)
    body = { build: build, contig: contig, length: length }
    if params[:start].present? || params[:stop].present?
      start = Integer(params[:start].to_s, exception: false)
      stop = Integer(params[:stop].to_s, exception: false)
      return render_error("start and stop must be whole numbers") unless start && stop

      body.merge!(start: start, stop: [ stop, length ].min,
                  bases: ReadReference.bases(build: build, contig: contig, start: start, stop: stop))
    end
    render json: body
  rescue ArgumentError => e
    render_error(e.message)
  rescue ReadReference::Unavailable => e
    render json: { error: e.message }, status: :not_found
  end
end
