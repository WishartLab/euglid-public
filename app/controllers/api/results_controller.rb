class Api::ResultsController < Api::BaseController
  # GET /api/results/:job_id
  def data
    job = Job.find_by(job_id: params[:job_id])
    return unless authorize_job_read!(job)

    unless job.completed?
      return render json: {
        job_id: job.job_id,
        status: job.status,
        progress: job.progress,
        current_step: job.current_step
      }
    end

    genome = Genome.find_by(accession_number: job.result_accession)
    return render_not_found("Result genome") unless genome

    if genome.cgview_json.present?
      render json: genome.cgview_json
    elsif genome.cgview_json_path.present? && File.exist?(genome.cgview_json_path)
      send_file genome.cgview_json_path, type: "application/json", disposition: "inline"
    else
      render_not_found("CGView data")
    end
  end
end
