class Api::EukaryoteVariantsController < Api::BaseController
  SAVED_SELECTION_LIMIT = 1_000
  before_action :load_job!, except: %i[references bundle_status]
  rescue_from EukaryoteVariantArtifacts::Unavailable, with: :artifacts_unavailable
  rescue_from ArgumentError, with: :invalid_request

  def references
    # Only what a submission can use: each assembly's newest available bundle, for
    # a genome in the catalogue. A rebuild's predecessor, a retired or failed
    # bundle and one still being built are not offered; an older bundle stays
    # readable for the jobs that used it.
    bundles = VariantReferenceBundle.where(status: "ready").joins(:genome).where(genomes: { status: "complete" })
                                    .includes(:genome).order(:assembly_accession, created_at: :desc, id: :desc)
                                    .select(&:available?).uniq(&:assembly_accession)
    render json: { references: bundles.map(&:public_metadata), max_upload_bytes: VcfUploadPolicy.max_bytes,
                   max_records: VcfUploadPolicy.eukaryote_max_records }
  end

  # GET /api/genomes/:accession/variant_bundle
  #
  # Whether a genome has a variant bundle or one is building: what the genome
  # page needs to offer the VCF workflow. Bundles are built for every complete
  # genome by `rake variants:references:add_all`; visitors no longer request them.
  def bundle_status
    genome = Genome.find_by(accession_number: params[:accession])
    return render_not_found("Genome") unless genome

    render json: bundle_state(genome)
  end

  def show
    render json: artifacts.public_manifest
  end

  def page
    render json: { variants: artifacts.page(params.fetch(:page, 0)) }
  end

  def detail
    render json: artifacts.detail(params[:ordinal])
  end

  # The table page a variant chosen on the map is on, under the current selection.
  def position
    render json: artifacts.position(params[:ordinal])
  end

  def density
    render json: artifacts.density
  end

  def genome_map
    render json: artifacts.genome_map(contig: params[:contig], start: params[:start], stop: params[:end])
  end

  # The CGView map, on the same VariantController/VariantOverlay stack as the
  # human results page. Paths mirror /api/analysis_runs/:id/map/* exactly because
  # VariantFetcher builds them by name; `selection_id` rides along as an always-on
  # parameter so a saved filter narrows the map, its density ring and its gene
  # track together with the table.
  def map_manifest
    render json: artifacts.map_manifest
  end

  def map_variants
    render json: artifacts.map_columns(bounds: absolute_bounds, limit: requested_max, impacts: requested_impacts)
  end

  def map_density
    render json: artifacts.map_density(impacts: requested_impacts)
  end

  def map_genes
    render json: artifacts.map_genes(all: params[:all] == "1")
  end

  # VariantController asks for these once on init; they belong to the legacy
  # viewer's own table, which this page replaces. Answer honestly rather than 404.
  def map_empty
    render json: { rows: [], variants: [], genes: [], page: 1, per: 0, filtered_total: 0 }
  end

  # The annotated VCF, its index, the summaries and the run receipt. Under a saved
  # selection the VCF and index are the filtered ones EukaryoteVariantExportJob
  # prepared (409 until then), and the receipt carries the selection's filters.
  def download
    kind = params.fetch(:kind, "vcf")
    if kind == "manifest"
      send_data JSON.pretty_generate(artifacts.public_manifest), filename: "#{download_name}.manifest.json", type: "application/json"
    elsif saved_selection && %w[vcf index].include?(kind)
      path = artifacts.export(kind)
      send_file path, filename: "#{download_name}.#{kind == 'vcf' ? 'vcf.gz' : 'vcf.gz.csi'}", disposition: "attachment",
                      type: "application/octet-stream"
    elsif saved_selection && kind == "density"
      send_data JSON.generate(artifacts.density), filename: "#{download_name}.density.json", type: "application/json"
    elsif saved_selection
      raise ArgumentError, "Unknown download for a saved selection"
    else
      path = artifacts.download(kind)
      send_file path, filename: "#{@job.job_id}.#{File.basename(path)}", disposition: "attachment", type: "application/octet-stream"
    end
  end

  # Saves a filter. The bioservice applies it to the result's tables on every read,
  # so it is ready at once; reusing a saved filter returns the same identifier.
  def create_selection
    # Shared results are read-only; saved filters and exports belong to the
    # submitter. A published example also takes saved filters, so visitors can try
    # them: a filter is one row under SAVED_SELECTION_LIMIT, and exports stay closed.
    return render_not_found("Job") unless authorized_to_manage_job?(@job) || PublicResults.public_job?(@job)
    raw = params.fetch(:filters, ActionController::Parameters.new)
    raise ArgumentError, "filters must be an object" unless raw.is_a?(ActionController::Parameters)
    filters = EukaryoteVariantSelection.normalize_filters(raw.permit!.to_h)
    metadata = artifacts.manifest
    raise ArgumentError, "Unknown sample" if filters["sample"] && !metadata.fetch("samples").include?(filters["sample"])
    raise ArgumentError, "Unknown contig" if filters["contig"] && !metadata.dig("reference", "contigs").key?(filters["contig"])
    digest = Digest::SHA256.hexdigest(filters.to_json)
    record = nil
    # Serialized per job so two tabs saving the same filter get one row.
    @job.with_lock do
      selections = @job.eukaryote_variant_selections
      record = selections.find_by(filter_digest: digest)
      if record
        record.touch
      else
        # The results page saves each set of filters as the reader changes them,
        # so a long session fills the cap. The least recently used selection with
        # no filtered VCF makes room: it is only a saved query, and reusing its
        # filters saves it again.
        if selections.count >= SAVED_SELECTION_LIMIT
          selections.where(export_status: "none").order(:updated_at, :id).first&.destroy!
        end
        if selections.count < SAVED_SELECTION_LIMIT
          record = selections.create!(filter_digest: digest, filters: filters, status: "completed")
        end
      end
    end
    return render_error("This submission has reached its saved-filter limit", status: :too_many_requests) unless record
    render json: selection_json(record), status: :created
  end

  def selection
    record = @job.eukaryote_variant_selections.find_by(id: params[:selection_id])
    return render_not_found("Selection") unless record
    render json: selection_json(record)
  end

  # Prepares a saved selection's filtered VCF for download, once.
  def export_selection
    return render_not_found("Job") unless authorized_to_manage_job?(@job)
    record = @job.eukaryote_variant_selections.find_by(id: params[:selection_id])
    return render_not_found("Selection") unless record
    artifacts  # an old-format result is upgraded before anything is exported from it
    raise EukaryoteVariantArtifacts::Upgrading, EukaryoteVariantArtifacts::UPGRADE_MESSAGE unless artifacts.upgraded?
    enqueue = false
    record.with_lock do
      unless record.export_ready? || %w[queued running].include?(record.export_status)
        record.update!(export_status: "queued", export_error: nil)
        enqueue = true
      end
    end
    if enqueue
      begin
        EukaryoteVariantExportJob.perform_async(record.id)
      rescue => error
        record.update!(export_status: "failed", export_error: "Could not queue the export. Please retry.")
        Rails.logger.error("Eukaryote export enqueue failed: #{error.class}")
        return render_error(record.export_error, status: :service_unavailable)
      end
    end
    render json: selection_json(record.reload), status: :accepted
  end

  private

  HUMAN_TAXON = 9606

  def bundle_state(genome)
    bundle = genome.variant_reference_bundles.listed.order(id: :desc).to_a.find(&:available?) ||
             genome.variant_reference_bundles.where(status: %w[preparing building]).order(id: :desc).first
    if bundle&.available?
      return { status: "available", bundle_id: bundle.id, annotation_release: bundle.annotation_release,
               sources: Array(bundle.metadata["sources"]).map { |s| s["name"] } }
    end
    return { status: "building", bundle_id: bundle.id } if bundle

    if genome.organism_id.to_i == HUMAN_TAXON || genome.accession_number == Grch38Contigs::ASSEMBLY_ACCESSION
      return { status: "ineligible", reason: "Human VCFs use the human workbench on EUGLID Variants" }
    end
    unless genome.status == "complete"
      return { status: "ineligible", reason: "This genome is not built yet" }
    end

    { status: "none" }
  end

  def load_job!
    @job = Job.find_by(job_id: params[:job_id], job_type: :eukaryote_vcf)
    return unless authorize_job_read!(@job)
    render_error("Results are not ready", status: :conflict) unless @job.completed?
  end

  # The saved selection a read is narrowed by (`selection_id`), or nil for all variants.
  def saved_selection
    return @saved_selection if defined?(@saved_selection)
    return @saved_selection = nil if params[:selection_id].blank? || action_name.in?(%w[selection export_selection])

    @saved_selection = @job.eukaryote_variant_selections.find_by(id: params[:selection_id]) ||
                       raise(EukaryoteVariantArtifacts::Unavailable, "Unknown saved selection")
  end

  def artifacts
    @artifacts ||= EukaryoteVariantArtifacts.new(@job, selection: saved_selection).tap(&:request_upgrade!)
  end

  def download_name
    saved_selection ? "#{@job.job_id}.selection_#{saved_selection.id}" : @job.job_id
  end

  # Lenient on purpose, as the human map is: VariantController sends
  # `max=Infinity` for an uncapped default request, which must read as the cap.
  def absolute_bounds
    from = Integer(params[:absStart], exception: false)
    to = Integer(params[:absEnd], exception: false)
    return nil unless from && to && from >= 1 && to >= from
    [ from, to ]
  end

  def requested_max
    (Integer(params[:max], exception: false) || EukaryoteVariantArtifacts::MAP_DEFAULT_MAX)
      .clamp(1, EukaryoteVariantArtifacts::MAP_DEFAULT_MAX)
  end

  # Impact classes to draw, from the legend's toggles. Absent means every class;
  # an unknown name is a bad request rather than an empty map.
  def requested_impacts
    return nil if params[:impacts].blank?
    impacts = params[:impacts].to_s.split(",").uniq
    raise ArgumentError, "Unknown impact" unless (impacts - EukaryoteVariantArtifacts::IMPACTS).empty?
    impacts
  end

  def selection_json(record)
    { id: record.id, status: "completed", filters: record.filters,
      export: { status: record.export_ready? ? "completed" : (record.export_status == "completed" ? "none" : record.export_status),
                error: record.export_error } }
  end

  # `upgrading` tells the page to check back: the result is being given its tables.
  def artifacts_unavailable(error)
    render json: { error: error.message, upgrading: error.is_a?(EukaryoteVariantArtifacts::Upgrading) }, status: :conflict
  end

  def invalid_request(error)
    render_error(error.message)
  end
end
