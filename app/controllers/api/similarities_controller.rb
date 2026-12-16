class Api::SimilaritiesController < ApplicationController
  QUERY_FIELDS = %w[version chromosome target identity coverage max_evalue gene start stop offset limit closest].freeze
  # Must match SCHEMA_VERSION in bioservice/services/similarity_artifacts.py.
  SCHEMA_VERSION = 2

  def show
    genome = Genome.find_by!(accession_number: params[:accession])
    path = manifest_path(genome)
    return unavailable unless path && File.file?(path)

    overview = JSON.parse(File.read(path))
    if source_changed?(genome, overview)
      return render json: { error: "Similarity data needs to be rebuilt", code: "rebuild_required" }, status: :conflict
    end
    render json: overview if stale?(etag: overview.fetch("version"), public: true)
  rescue ActiveRecord::RecordNotFound
    render json: { error: "Genome not found" }, status: :not_found
  rescue JSON::ParserError, KeyError
    unavailable
  end

  def matches
    query
  end

  def match
    query(hit_id: params[:id])
  end

  private

  def query(extra = {})
    genome = Genome.find_by!(accession_number: params[:accession])
    path = manifest_path(genome)
    return unavailable unless path && File.file?(path)
    overview = JSON.parse(File.read(path))
    if source_changed?(genome, overview)
      return render json: { error: "Similarity data needs to be rebuilt", code: "rebuild_required" }, status: :conflict
    end
    result = BioServiceClient.similarity_matches(genome, params.permit(*QUERY_FIELDS).to_h.merge(extra))
    render json: result
  rescue ActiveRecord::RecordNotFound
    render json: { error: "Genome not found" }, status: :not_found
  rescue BioServiceClient::Unavailable
    render json: { error: "Similarity service is temporarily unavailable. Please retry." }, status: :service_unavailable
  rescue BioServiceClient::Error => error
    status = [ 404, 422 ].include?(error.status) ? error.status : 503
    render json: { error: status == 422 ? "Invalid filters or changed data. Reload the overview and check the selected range." : "Similarity results are unavailable. Retry or narrow the filters." }, status: status
  rescue JSON::ParserError, KeyError
    unavailable
  end

  def manifest_path(genome)
    return if genome.similarity_tsv_path.blank?
    File.join(File.dirname(genome.similarity_tsv_path), "similarity", "manifest.json")
  end

  def source_changed?(genome, overview)
    path = genome.similarity_tsv_path
    return true unless File.file?(path) && overview["schema_version"] == SCHEMA_VERSION
    stat = File.stat(path)
    source = overview.fetch("source")
    stat.size != source["bytes"] || (stat.mtime.to_r * 1_000_000_000).to_i != source["mtime_ns"]
  end

  def unavailable
    render json: { error: "Protein similarity has not been prepared for this genome.", code: "not_prepared" }, status: :not_found
  end
end
