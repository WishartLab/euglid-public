class Api::VariantsController < Api::BaseController
  before_action :find_job, only: [ :data, :manifest, :default_subset, :range, :details, :sequence, :density, :table, :export, :genes ]

  # The reference genome whose gene annotations back the gene track. The VCF
  # pipeline is GRCh38-only, so this is fixed; the per-job manifest still carries
  # genome_accession (used as the query key, kept in sync with the data).
  HUMAN_GENOME_ACCESSION = "GCF_000001405.40".freeze

  # GET /api/variant/:job_id
  def data
    return render_job_pending unless @job.completed?

    # TODO: Return VCF processing results
    render json: {
      job_id: @job.job_id,
      status: @job.status,
      result_accession: @job.result_accession
    }
  end

  # GET /api/uploads/:job_id/manifest
  def manifest
    manifest_path = upload_dir.join("variants.manifest.json")
    return render_not_found("Manifest") unless File.exist?(manifest_path)

    send_file manifest_path, type: "application/json", disposition: "inline"
  end

  # GET /api/uploads/:job_id/variants/default
  def default_subset
    file_path = upload_dir.join("variants.default_subset.json")
    return render_not_found("Default variants") unless File.exist?(file_path)

    send_file file_path, type: "application/json", disposition: "inline"
  end

  # GET /api/uploads/:job_id/variants/range?absStart=0&absEnd=10000&max=20000&types=SNP,DEL
  # Proxies to the bioservice, which queries the job's normalized VCF (the
  # user's actual variants) — not the global ClinVar table.
  def range
    return render_error("absStart and absEnd are required") if params[:absStart].blank? || params[:absEnd].blank?

    payload = {
      vcf_file_path: vcf_file_path,
      abs_start: params[:absStart].to_i,
      abs_end: params[:absEnd].to_i,
      max_variants: params.fetch(:max, 20_000).to_i
    }
    types = params[:types].to_s.split(",").map(&:strip).reject(&:blank?)
    payload[:types] = types if types.any?

    render json: BioServiceClient.post("/vcf/range", payload, timeout: BioServiceClient::LOOKUP_TIMEOUT)
  rescue BioServiceClient::Error => e
    render_error("Variant range query failed: #{e.message}", status: :bad_gateway)
  end

  # GET /api/uploads/:job_id/variants/details?positions=12345,67890
  # Returns full per-variant records (genotype/zygosity/quality + ClinVar) for
  # the given absolute positions, read from the job's normalized VCF.
  def details
    positions = params[:positions].to_s.split(",").map(&:to_i).reject(&:zero?)
    return render_error("positions is required") if positions.empty?

    render json: BioServiceClient.post(
      "/vcf/details",
      { vcf_file_path: vcf_file_path, abs_positions: positions },
      timeout: BioServiceClient::LOOKUP_TIMEOUT,
    )
  rescue BioServiceClient::Error => e
    render_error("Variant details query failed: #{e.message}", status: :bad_gateway)
  end

  # GET /api/uploads/:job_id/variants/sequence?chrom=chr1&start=0&end=1000
  def sequence
    chrom = params[:chrom]
    start_pos = params[:start].to_i
    end_pos = params[:end].to_i

    chromosome = Chromosome.find_by(chr_accession: chrom)
    return render_not_found("Chromosome") unless chromosome

    subseq = ReferenceSequence.window(chromosome, start_pos, end_pos)
    render json: { chrom: chrom, start: start_pos, end: end_pos, sequence: subseq }
  end

  # GET /api/uploads/:job_id/variants/density
  # The pipeline writes a single density file covering all contigs, so the
  # optional `chrom`/`binSize` params are ignored here.
  def density
    file_path = upload_dir.join("variants_density.json")
    return render_not_found("Density data") unless File.exist?(file_path)

    send_file file_path, type: "application/json", disposition: "inline"
  end

  # GET /api/uploads/:job_id/variants/table
  # Researcher table of ClinVar-matched variants (significant + benign). Reads
  # the bounded variants.table.json artifact; lazily asks the bioservice to
  # build it for uploads processed before the artifact existed. Filtering,
  # sorting and pagination are done here in Ruby (the set is small).
  def table
    data = load_table_json
    return render_not_found("Variant table") unless data

    rows = filtered_rows(data)
    filtered_total = rows.size
    page = [ params.fetch(:page, 1).to_i, 1 ].max
    per  = params.fetch(:per, 100).to_i.clamp(1, 1000)
    paged = rows[(page - 1) * per, per] || []

    render json: {
      rows: paged,
      page: page,
      per: per,
      filtered_total: filtered_total,
      match_count: data["match_count"],
      significant_count: data["significant_count"],
      not_in_db_count: data["not_in_db_count"],
      genotypes_available: data["genotypes_available"]
    }
  end

  # GET /api/uploads/:job_id/variants/export?format=csv|tsv|json|vcf&...filters
  # Exports the *current filtered view* (defaults to significant). CSV/TSV/JSON
  # are built here from the artifact; VCF is produced by the bioservice from the
  # normalized VCF (original header + matching records).
  def export
    data = load_table_json
    return render_not_found("Variant table") unless data
    rows = filtered_rows(data)
    format = params[:format].to_s.downcase

    case format
    when "csv", "tsv"
      sep = format == "tsv" ? "\t" : ","
      mime = format == "tsv" ? "text/tab-separated-values" : "text/csv"
      send_data table_delimited(rows, sep), filename: "variants.#{format}", type: mime
    when "json"
      send_data JSON.pretty_generate("research_use_notice" => VariantResearchUse::HUMAN, "rows" => rows), filename: "variants.json", type: "application/json"
    when "vcf"
      resp = BioServiceClient.post(
        "/vcf/export_vcf",
        { vcf_file_path: vcf_file_path, abs_positions: rows.map { |r| r["abs_pos"] } },
        timeout: BioServiceClient::LOOKUP_TIMEOUT,
      )
      vcf = resp["vcf"].to_s.sub(/^#CHROM/, "##EUGLIDResearchUse=#{VariantResearchUse::HUMAN}\n#CHROM")
      send_data vcf, filename: "variants.vcf", type: "text/plain"
    else
      render_error("Unsupported export format: #{format.presence || '(none)'}")
    end
  rescue BioServiceClient::Error => e
    render_error("VCF export failed: #{e.message}", status: :bad_gateway)
  end

  # GET /api/uploads/:job_id/variants/genes?types=SNP,DEL&chrom=chr17
  # The genes (from the reference genome already loaded in Postgres) that contain
  # at least one of the map's SIGNIFICANT variants. Drives the gene track: a
  # sparse set tied to exactly what's plotted, so it stays small. Mirrors the
  # map's type/chromosome filters; significance is always significant-only.
  def genes
    data = load_table_json
    return render_not_found("Variant table") unless data

    manifest = load_manifest_json
    return render_not_found("Manifest") unless manifest

    genome_accession  = manifest["genome_accession"].presence || HUMAN_GENOME_ACCESSION
    contig_accessions = manifest["contig_accessions"] || {}
    acc_to_chrom      = contig_accessions.invert

    # Group significant variant positions by chromosome accession (NC_*).
    positions_by_acc = Hash.new { |h, k| h[k] = [] }
    significant_rows_for_genes(data).each do |r|
      acc = contig_accessions[r["chrom"]]
      next unless acc
      pos = r["pos"].to_i
      positions_by_acc[acc] << pos if pos.positive?
    end

    genes = []
    seen  = {}
    positions_by_acc.each do |acc, positions|
      positions.uniq!
      hit_genes_for(genome_accession, acc, positions).each do |g|
        key = g.gene_id || "#{g.symbol}:#{g.start}:#{g.stop}"
        next if seen[key]
        seen[key] = true
        genes << {
          gene_id: g.gene_id,
          symbol: g.symbol,
          chrom: acc_to_chrom[acc],
          chromosome_accession: acc,
          start: g.start,
          stop: g.stop,
          strand: g.orientation == "minus" ? -1 : 1,
          biotype: g.gene_type
        }
      end
    end

    genes.sort_by! { |g| [ g[:chrom].to_s, g[:start].to_i ] }
    render json: { genes: genes, count: genes.size }
  end

  private

  # Load variants.table.json; if absent, ask the bioservice to build it (lazy
  # path for uploads processed before this artifact existed), then read it.
  def load_table_json
    path = upload_dir.join("variants.table.json")
    unless File.exist?(path)
      begin
        BioServiceClient.post(
          "/vcf/build_table",
          { vcf_file_path: vcf_file_path },
          timeout: BioServiceClient::LOOKUP_TIMEOUT,
        )
      rescue BioServiceClient::Error => e
        Rails.logger.warn("[variants#table] lazy build_table failed: #{e.message}")
        return nil
      end
    end
    return nil unless File.exist?(path)
    JSON.parse(File.read(path))
  rescue JSON::ParserError => e
    Rails.logger.error("[variants#table] malformed table json: #{e.message}")
    nil
  end

  # Read variants.manifest.json (genome_accession + contig_accessions). Unlike
  # the table artifact it's always written by the pipeline, so no lazy build.
  def load_manifest_json
    path = upload_dir.join("variants.manifest.json")
    return nil unless File.exist?(path)
    JSON.parse(File.read(path))
  rescue JSON::ParserError => e
    Rails.logger.error("[variants#genes] malformed manifest json: #{e.message}")
    nil
  end

  # The significant table rows that drive the gene track, mirroring the map's
  # type/chromosome filters. Significance is forced on (the map is significant-
  # only) regardless of the significance param.
  def significant_rows_for_genes(data)
    rows = (data["rows"] || []).select { |r| r["significant"] }

    types = params[:types].to_s.split(",").map(&:strip).reject(&:blank?)
    rows = rows.select { |r| types.include?(r["type"]) } if types.any?

    chrom = params[:chrom].presence
    rows = rows.select { |r| r["chrom"] == chrom } if chrom && chrom != "all"
    rows
  end

  # Distinct genes on one chromosome that contain at least one of `positions`.
  # The EXISTS/unnest predicate returns only genes that actually overlap a
  # variant (no over-fetch of the whole chromosome), so the result stays sparse.
  def hit_genes_for(genome_accession, chromosome_accession, positions)
    return [] if positions.empty?

    Gene
      .where(genome_accession: genome_accession, chromosome_accession: chromosome_accession)
      .where.not(start: nil).where.not(stop: nil)
      .where(
        "EXISTS (SELECT 1 FROM unnest(ARRAY[?]::bigint[]) p WHERE p BETWEEN genes.start AND genes.stop)",
        positions
      )
      .select(:gene_id, :symbol, :chromosome_accession, :start, :stop, :orientation, :gene_type)
  end

  # Apply significance/type/chromosome/search filters + sort (no pagination).
  def filtered_rows(data)
    rows = data["rows"] || []

    # Default to clinically significant; significance=all includes benign matches.
    rows = rows.select { |r| r["significant"] } unless params[:significance].to_s == "all"

    types = params[:types].to_s.split(",").map(&:strip).reject(&:blank?)
    rows = rows.select { |r| types.include?(r["type"]) } if types.any?

    chrom = params[:chrom].presence
    rows = rows.select { |r| r["chrom"] == chrom } if chrom && chrom != "all"

    q = params[:q].to_s.strip.downcase
    if q.present?
      rows = rows.select do |r|
        cv = r["clinvar"] || {}
        [ cv["gene_info"], cv["disease_names"], cv["rs_id"], cv["clinical_significance"], r["chrom"] ]
          .compact.any? { |s| s.to_s.downcase.include?(q) }
      end
    end

    sort_rows(rows, params[:sort], params[:dir])
  end

  SORT_KEYS = {
    "position"     => ->(r) { r["abs_pos"] || 0 },
    "type"         => ->(r) { r["type"].to_s },
    "significance" => ->(r) { r.dig("clinvar", "clinical_significance").to_s },
    "review"       => ->(r) { r.dig("clinvar", "review_stars") || -1 },
    "gene"         => ->(r) { r.dig("clinvar", "gene_info").to_s },
    "condition"    => ->(r) { r.dig("clinvar", "disease_names").to_s },
    "qual"         => ->(r) { r["qual"] || -Float::INFINITY }
  }.freeze

  def sort_rows(rows, sort, dir)
    key = SORT_KEYS[sort.to_s] || SORT_KEYS["position"]
    sorted = rows.sort_by { |r| key.call(r) }
    dir.to_s == "desc" ? sorted.reverse : sorted
  end

  def table_delimited(rows, sep)
    require "csv"
    headers = %w[
      chrom pos ref alt type significant clinical_significance review_status review_stars
      gene molecular_consequence condition rs_id variation_id
      zygosity read_depth vaf genotype_quality qual
    ]
    "# #{VariantResearchUse::HUMAN}\n" + CSV.generate(col_sep: sep) do |csv|
      csv << headers
      rows.each do |r|
        cv = r["clinvar"] || {}
        g = r["genotype"] || {}
        csv << [
          r["chrom"], r["pos"], r["ref"], r["alt"], r["type"], r["significant"],
          cv["clinical_significance"], cv["review_status"], cv["review_stars"],
          cv["gene_info"], cv["molecular_consequence"], cv["disease_names"],
          cv["rs_id"], cv["variation_id"],
          g["zygosity"], g["read_depth"], g["vaf"], g["genotype_quality"], r["qual"]
        ]
      end
    end
  end

  # Resolves and authorizes in one step, so no action can acquire a job without
  # the check. Both outcomes render the same 404 — see authorize_job_read!.
  def find_job
    @job = Job.find_by(job_id: params[:job_id])
    authorize_job_read!(@job)
  end

  def upload_dir
    # find_job has already resolved the request to a server-generated job id;
    # never use the raw path parameter for filesystem access.
    Rails.root.join("data", "uploads", @job.job_id)
  end

  # Absolute path to the job's uploaded VCF. The bioservice derives the
  # normalized `.vcf.gz` / `.manifest.json` siblings from this stem; the raw
  # upload itself is deleted after processing, but the path (stem) is what the
  # query methods need.
  def vcf_file_path
    @job.genome_file_path.presence || upload_dir.join("variants.vcf").to_s
  end

  def render_job_pending
    render json: {
      job_id: @job.job_id,
      status: @job.status,
      progress: @job.progress,
      current_step: @job.current_step
    }
  end
end
