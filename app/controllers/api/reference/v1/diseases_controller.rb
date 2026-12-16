class Api::Reference::V1::DiseasesController < Api::BaseController
  # Public, read-only reference records, like /api/hpo/search. This service
  # never reads jobs, analysis runs, samples, calls, or user assessments.
  def show
    response.set_header("Cache-Control", "no-store")
    render json: ReferenceData::Disease.new(
      params[:mondo_id], params.slice(:assembly, :include, :page_size, :cursor).to_unsafe_h,
      collection: params[:collection]
    ).call
  rescue ReferenceData::Disease::Error => e
    render json: { error: { code: e.code, message: e.message } }, status: e.status
  rescue ActiveRecord::ActiveRecordError => e
    Rails.logger.error("Reference disease API: #{e.class}")
    render json: { error: { code: "reference_data_unavailable", message: "Reference data could not be read" } },
           status: :service_unavailable
  end
end
