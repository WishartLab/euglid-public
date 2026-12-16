class Api::SubmissionsController < Api::BaseController
  # Read-only serving of the per-submission comparison artifacts the bioservice
  # writes into the job's upload dir for a Track-A match:
  #   data/uploads/<job_id>/comparison.json          (cgview-comparative-v1)
  #   data/uploads/<job_id>/comparison.metadata.json
  #
  # Unlike Api::ComparativeController (which serves the arbitrary accession-pair
  # cache and validates GCA/GCF), this resolves by job_id, because the upload is
  # not an NCBI accession. The results page mounts ComparativeGenomeViewer with
  # dataUrl="/api/uploads/<job_id>/comparison".
  JOB_ID_RE = /\A[a-zA-Z0-9_]+\z/ # job_<hex>; also guards against path traversal

  # GET /api/uploads/:job_id/comparison
  def comparison
    return unless authorize_job_read!(Job.find_by(job_id: params[:job_id]))

    serve(params[:job_id], "comparison.json")
  end

  # GET /api/uploads/:job_id/comparison/metadata
  def comparison_metadata
    return unless authorize_job_read!(Job.find_by(job_id: params[:job_id]))

    serve(params[:job_id], "comparison.metadata.json")
  end

  def genes
    return unless authorize_job_read!(Job.find_by(job_id: params[:job_id]))

    serve(params[:job_id], "genes.json")
  end

  def assembly_report
    return unless authorize_job_read!(Job.find_by(job_id: params[:job_id]))
    return head :not_found unless comparison_complete?

    serve(params[:job_id], "assembly.report.json")
  end

  # The upload's own CGView map (bioservice services/submission_map.py), which
  # the results page opens on. Results saved before comparisons wrote one have
  # none until `rake submissions:build_maps` builds it from their artifacts.
  def submission_map
    return unless authorize_job_read!(Job.find_by(job_id: params[:job_id]))
    return head :not_found unless comparison_complete?

    serve(params[:job_id], "submission.cgview.json")
  end

  # Helixer's predictions added to the results (HelixerPrediction): the genes
  # and the evidence on transferred genes, and the map's layer of its own.
  # Served once the prediction has completed, never part-written.
  def helixer
    job = Job.find_by(job_id: params[:job_id])
    return unless authorize_job_read!(job)
    return head :not_found unless helixer_completed?(job)

    serve(params[:job_id], "helixer.json")
  end

  def helixer_map
    job = Job.find_by(job_id: params[:job_id])
    return unless authorize_job_read!(job)
    return head :not_found unless helixer_completed?(job)

    serve(params[:job_id], "helixer.cgview.json")
  end

  # Files a completed Helixer prediction adds to the downloads.
  HELIXER_DOWNLOADS = {
    "gene_models.gff3" => "text/plain", "helixer.gff3" => "text/plain",
    "helixer.json" => "application/json", "helixer.run.json" => "application/json"
  }.freeze

  DOWNLOADS = {
    "alignment.paf" => "text/plain", "protein_alignment.gff3" => "text/plain",
    "transferred_genes.gff3" => "text/plain", "candidate_genes.tsv" => "text/tab-separated-values",
    "ambiguous_genes.tsv" => "text/tab-separated-values", "unsupported_genes.tsv" => "text/tab-separated-values",
    "unaligned_regions.tsv" => "text/tab-separated-values", "assembly_differences.bedpe" => "text/plain",
    "transferred_proteins.faa" => "text/plain",
    "busco_full_table.tsv" => "text/tab-separated-values", "contamination.tsv" => "text/tab-separated-values",
    "completeness_upload.log" => "text/plain", "completeness_reference.log" => "text/plain",
    "assembly.report.json" => "application/json", "run.receipt.json" => "application/json",
    "genes.json" => "application/json", "submission.cgview.json" => "application/json",
    **HELIXER_DOWNLOADS
  }.freeze

  def download
    job = Job.find_by(job_id: params[:job_id])
    return unless authorize_job_read!(job)

    filename = params[:artifact]
    return head :not_found unless DOWNLOADS.key?(filename)
    return head :not_found if HELIXER_DOWNLOADS.key?(filename) && !helixer_completed?(job)
    unless %w[alignment.paf protein_alignment.gff3 run.receipt.json].include?(filename)
      return head :not_found unless comparison_complete?
    end

    path = artifact_path(params[:job_id], filename)
    return head :not_found unless path && File.file?(path)

    send_file path, type: DOWNLOADS.fetch(filename), disposition: "attachment", filename: filename
  end

  private

  def helixer_completed?(job)
    job&.helixer_prediction&.completed? || false
  end

  def comparison_complete?
    marker = artifact_path(params[:job_id], "comparison.metadata.json")
    marker && File.file?(marker) && File.size?(marker)
  end

  def serve(job_id, filename)
    path = artifact_path(job_id, filename)
    return head :not_found unless path && File.exist?(path)

    send_file path, type: "application/json", disposition: "inline"
  end

  # Honors UPLOADS_DIR (same env the bioservice reads) so both services agree on
  # the shared volume; defaults to <RAILS_ROOT>/data/uploads.
  def uploads_dir
    ENV["UPLOADS_DIR"].presence || Rails.root.join("data", "uploads").to_s
  end

  def artifact_path(job_id, filename)
    return nil if job_id.blank? || !job_id.match?(JOB_ID_RE)

    File.join(uploads_dir.to_s, job_id, filename)
  end
end
