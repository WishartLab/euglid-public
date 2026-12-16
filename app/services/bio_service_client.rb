# Thin HTTP client wrapping calls to the FastAPI bioservice.
# Centralizes the base URL and the shared-secret header so Sidekiq jobs
# only need to know which endpoint they want.
class BioServiceClient
  class Error < StandardError
    # detail: the bioservice's own explanation (FastAPI's "detail"), when its
    # answer carried one. Some are written for the submitter — the comparison's
    # time budget — and a caller that knows which can pass them on.
    attr_reader :status, :detail
    def initialize(message, status: nil, detail: nil)
      super(message)
      @status = status
      @detail = detail
    end
  end
  class Unavailable < Error; end
  # The bioservice was reached but did not answer within this client's wait.
  class TimedOut < Unavailable; end

  DEFAULT_TIMEOUT  = 60 * 60 * 6 # 6 hours — bio pipelines can be long
  LOOKUP_TIMEOUT   = 45          # Short timeout for interactive GET lookups
  RESULT_TIMEOUT   = 60          # A results page read; the slowest measured is ~2 s

  def self.similarity_matches(genome, filters)
    post("/similarity/query", filters.merge("tsv_path" => genome.similarity_tsv_path), timeout: 15)
  end

  # The PDB chain and AlphaFold DB model showing one residue of a protein, or
  # with no `position` the whole protein (docs/ARCHITECTURE.md, "Protein
  # structures"). Interactive: a reader is waiting, so it stays on
  # BIO_SERVICE_URL. A first look at a protein fetches its files (a few
  # seconds); later ones are read from the cache.
  def self.resolve_structure(uniprot_accession:, sequence:, position: nil, uniprot_isoform: nil, ref_aa: nil)
    post("/structures/resolve", {
      uniprot_accession: uniprot_accession, uniprot_isoform: uniprot_isoform,
      sequence: sequence, position: position, ref_aa: ref_aa
    }, timeout: LOOKUP_TIMEOUT)
  end

  # A missense variant modelled on its wild-type structure (VariantModel). Batch
  # work, seconds to a few minutes on the CPU, so it runs on the pipeline host
  # from VariantModelJob, never inside a request. `out_dir` goes out as its real
  # path, because the pipeline host mounts the data directory at that path.
  def self.model_variant(template:, chain:, residue:, ref_aa:, alt_aa:, out_dir:, fingerprint:, ins_code: "")
    post("/structures/mutant", {
      template: template, chain: chain, residue: residue.to_s, ins_code: ins_code.to_s,
      ref_aa: ref_aa, alt_aa: alt_aa, out_dir: portable_path(out_dir), fingerprint: fingerprint
    }, timeout: 30 * 60, url: pipeline_url)
  end

  def self.build_similarity(genome, catalog_path)
    post("/similarity/build", { accession: genome.accession_number,
      tsv_path: genome.similarity_tsv_path, catalog_path: catalog_path })
  end

  def self.import_variant_reference(bundle)
    post("/variants/eukaryote/reference-inputs", {
      bundle_id: bundle.id, assembly_accession: bundle.assembly_accession,
      known_variants: bundle.preparation["known_variants"]
    }.compact, url: pipeline_url)
  end

  def self.prepare_variant_reference(bundle)
    post("/variants/eukaryote/reference", {
      bundle_id: bundle.id, assembly_accession: bundle.assembly_accession,
      annotation_release: bundle.annotation_release, preparation: bundle.preparation
    }, url: pipeline_url)
  end

  def self.process_eukaryote_vcf(job)
    bundle = job.variant_reference_bundle
    post("/process/eukaryote-vcf", {
      job_id: job.job_id, vcf_file_path: portable_path(job.genome_file_path),
      bundle_manifest: bundle.manifest_path, bundle_digest: bundle.digest,
      sources: job.eukaryote_options.fetch("sources", []),
      max_records: VcfUploadPolicy.eukaryote_max_records
    }, url: pipeline_url)
  end

  # The assembly a FASTA submission names by accession, downloaded by the
  # pipeline host as NCBI packages it, to zip_path on the shared data disk
  # (GenomeAccessionFetch). success: false carries a message for the submitter:
  # an accession NCBI does not have, one over max_sequence_length bases, or NCBI
  # out of reach. A pea-sized assembly (1 GB package) takes about a minute.
  def self.fetch_assembly(accession:, zip_path:, max_sequence_length:)
    post("/genomes/fetch-assembly", {
      accession: accession, zip_path: portable_path(zip_path), max_sequence_length: max_sequence_length
    }, timeout: 2 * 60 * 60, url: pipeline_url)
  end

  # Normalizes one human VCF, or normalizes and merges separately-called trio
  # files, on the pipeline host. inputs: [{ path:, role: }]. REF is checked
  # against that host's own GRCh38 unless `reference` names another;
  # check_ref: false skips the check. The answer names normalization.json in
  # work_dir; see VcfNormalizer.request!.
  # inputs: [{ path:, role:, structural_paths: [], mitochondrial_path: }].
  # source_build "GRCh37" has the bioservice lift every file to GRCh38 first.
  def self.normalize_vcf(inputs:, work_dir:, reference: nil, check_ref: true, region: nil,
                         source_build: AssemblyGuard::GRCH38)
    payload = {
      inputs: inputs.map do |input|
        structural = Array(input[:structural_paths]).map { |path| portable_path(path) }
        { path: portable_path(input[:path]), role: input[:role],
          structural_paths: structural.presence,
          mitochondrial_path: input[:mitochondrial_path] && portable_path(input[:mitochondrial_path]) }.compact
      end,
      work_dir: portable_path(work_dir), reference: portable_path(reference), region: region
    }.compact
    payload[:check_ref] = false unless check_ref
    payload[:source_build] = source_build unless source_build == AssemblyGuard::GRCH38
    post("/process/vcf-normalize", payload, url: pipeline_url)
  end

  # Ranks a run's candidates by the patient's phenotype with Exomiser, on the
  # pipeline host (bioservice/tools/exomiser.py). `pedigree` is one hash per
  # sample column of the VCF: name, family, father, mother, sex, affected. The
  # answer names Exomiser's tables in work_dir, or says the host has no Exomiser
  # ("unavailable").
  def self.exomiser(vcf_path:, work_dir:, proband:, sex:, pedigree:, hpo_terms:)
    post("/variants/exomiser", {
      vcf_path: portable_path(vcf_path), work_dir: portable_path(work_dir),
      proband: proband, sex: sex, pedigree: pedigree, hpo_terms: hpo_terms
    }.compact, url: pipeline_url)
  end

  # AnnotSV over the run's structural records and stranger over the proband's
  # repeat calls, on the pipeline host (bioservice/tools/structural.py). The
  # answer names a JSONL of readings keyed by record identity in work_dir.
  def self.structural(vcf_path:, work_dir:, proband:)
    post("/variants/structural", {
      vcf_path: portable_path(vcf_path), work_dir: portable_path(work_dir), proband: proband
    }, url: pipeline_url)
  end

  # A case report's HTML as a PDF, rendered by WeasyPrint on the pipeline host
  # (bioservice/tools/report_pdf.py). Both paths are on the shared data disk.
  def self.render_pdf(html_path:, pdf_path:)
    post("/reports/pdf", {
      html_path: portable_path(html_path), pdf_path: portable_path(pdf_path)
    }, timeout: 300, url: pipeline_url)
  end

  # Runs of homozygosity for the proband and, with both parents, uniparental
  # disomy, on the pipeline host (bioservice/tools/homozygosity.py). The names
  # are sample columns of the VCF.
  def self.homozygosity(vcf_path:, work_dir:, proband:, mother: nil, father: nil)
    post("/variants/homozygosity", {
      vcf_path: portable_path(vcf_path), work_dir: portable_path(work_dir),
      proband: proband, mother: mother, father: father
    }.compact, url: pipeline_url)
  end

  # somalier's relatedness for every pair of the run's samples, on the pipeline
  # host (bioservice/tools/relatedness.py). `samples` is [{ name:, role:, sex: }],
  # names being sample columns of the VCF; FamilyCheck judges the answer.
  def self.relatedness(vcf_path:, work_dir:, samples:)
    post("/variants/relatedness", {
      vcf_path: portable_path(vcf_path), work_dir: portable_path(work_dir), samples: samples
    }, timeout: 600, url: pipeline_url)
  end

  # slivar's de novo test for the run's trio, on the pipeline host
  # (bioservice/tools/denovo_gate.py). `samples` is [{ name:, role:, sex: }] for the
  # proband and both parents; the answer names a table of the records that pass,
  # which DenovoGateRunAnnotator labels the run's rows from. A whole genome's
  # candidates take seconds; the subset over the file takes minutes.
  def self.denovo_gate(vcf_path:, work_dir:, samples:)
    post("/variants/denovo-gate", {
      vcf_path: portable_path(vcf_path), work_dir: portable_path(work_dir), samples: samples
    }, timeout: 1800, url: pipeline_url)
  end

  # A submission comparison runs on the pipeline host's comparison worker, apart
  # from its web service (bioservice/services/comparison_queue.py), so no request
  # stays open while it runs and a deploy does not restart it. Queueing answers
  # at once with the comparison's state; repeating an attempt changes nothing.
  def self.queue_comparison(payload)
    post("/comparative/submissions", payload, timeout: 60, url: pipeline_url)
  end

  # "state" is queued (with "ahead"), running (with "worker_alive" and "step"), completed
  # (with "result"), failed (with "error"), cancelled or unknown.
  def self.comparison_state(job_id)
    get("/comparative/submissions/#{ERB::Util.url_encode(job_id)}", timeout: 30, url: pipeline_url)
  end

  # One still queued never runs; one running is stopped within seconds, and
  # reads "running" with "cancel_requested" until it has. Answers with the state.
  def self.cancel_comparison(job_id)
    post("/comparative/submissions/#{ERB::Util.url_encode(job_id)}/cancel", {}, timeout: 30, url: pipeline_url)
  end

  # Helixer de novo prediction runs as Hugging Face Jobs, which the Helixer
  # service (a bioservice behind HELIXER_SERVICE_URL, the pipeline host's)
  # queues, starts and follows (bioservice/services/helixer_queue.py). Unset
  # means Helixer is not set up here: every prediction is recorded as
  # unavailable, and none of these is called.
  class NotConfigured < Error; end

  def self.helixer_url
    ENV["HELIXER_SERVICE_URL"].presence
  end

  def self.helixer_url!
    helixer_url || raise(NotConfigured, "HELIXER_SERVICE_URL is not set")
  end

  # Answers at once with the prediction's state, or "unavailable" with the
  # reason when the service has no Hugging Face account or the lineage no model.
  # Repeating an attempt changes nothing.
  def self.queue_helixer(job_id:, attempt:, upload_fasta_path:, out_dir:, lineage:)
    post("/helixer/submissions", {
      job_id: job_id, attempt: attempt, lineage: lineage, species: job_id,
      upload_fasta_path: portable_path(upload_fasta_path), out_dir: portable_path(out_dir)
    }, timeout: 60, url: helixer_url!)
  end

  # "state" is queued (with "ahead"), running (with "worker_alive" and "step"), completed
  # (with "result"), failed (with "error"), cancelled or unknown.
  def self.helixer_state(job_id)
    get("/helixer/submissions/#{ERB::Util.url_encode(job_id)}", timeout: 30, url: helixer_url!)
  end

  def self.cancel_helixer(job_id)
    post("/helixer/submissions/#{ERB::Util.url_encode(job_id)}/cancel", {}, timeout: 30, url: helixer_url!)
  end

  # The Hugging Face account, bucket, image, GPU types and models the Helixer
  # service would use (rake helixer:check). It asks Hugging Face, so it can be slow.
  def self.helixer_health
    get("/helixer/health", timeout: 600, url: helixer_url!)
  end

  # Adds a finished prediction to the comparison's results, on the pipeline
  # host, which holds the comparison's files and its copy of the upload. A
  # few minutes for a mammal: it reads the upload to check each predicted
  # coding sequence. Answers with "success", the "summary", Helixer's "run"
  # record, or "error_kind" and "error".
  def self.merge_helixer(job_id:, upload_dir:, upload_fasta_path:)
    post("/process/helixer-merge", {
      job_id: job_id, upload_dir: portable_path(upload_dir), upload_fasta_path: portable_path(upload_fasta_path)
    }, timeout: 2 * 60 * 60, url: pipeline_url)
  end

  # A read of a published other-eukaryote result (summary, rows, density, position,
  # detail, region, map/variants, map/density, map/genes), answered from its Parquet
  # tables by the bioservice on this host, which holds the files. `filters` are a
  # saved selection's; `params` are the endpoint's own fields.
  def self.eukaryote_result(op, job, filters: {}, **params)
    post("/variants/eukaryote/results/#{op}", {
      job_id: job.job_id, manifest_path: portable_path(job.variant_manifest_path), filters: filters
    }.merge(params.compact), timeout: RESULT_TIMEOUT)
  end

  # Builds the tables for a result published as JSON pages, on the pipeline host.
  def self.upgrade_eukaryote_result(job)
    post("/variants/eukaryote/results/upgrade", {
      job_id: job.job_id, manifest_path: portable_path(job.variant_manifest_path)
    }, url: pipeline_url)
  end

  # Writes a saved selection's records as a bgzipped VCF, on the pipeline host.
  def self.export_eukaryote_selection(selection)
    post("/variants/eukaryote/results/export", {
      job_id: selection.job.job_id, manifest_path: portable_path(selection.job.variant_manifest_path),
      selection_id: selection.id, filters: selection.query_filters
    }, url: pipeline_url)
  end

  def self.base_url
    ENV.fetch("BIO_SERVICE_URL", "http://localhost:8001")
  end

  # Where the batch pipelines run: FASTA matching and comparison, reference
  # builds and the other-eukaryote (SnpEff) pipeline. Unset means BIO_SERVICE_URL.
  # Production points it at the pipeline host (docs/DEPLOYMENT.md, "Pipeline
  # host"), which mounts the shared data directory at the same path.
  #
  # Interactive calls stay on BIO_SERVICE_URL: similarity queries, VCF ranges and
  # accession lookups serve a page someone is waiting on, and read files that are
  # local here. /similarity/build stays too, because it is handed a tempfile under
  # this host's /tmp.
  def self.pipeline_url
    ENV["BIO_SERVICE_PIPELINE_URL"].presence || base_url
  end

  # The real location of a path this app built, for a bioservice on another host.
  #
  # Some upload and reference paths are built from Rails.root, which is this
  # release's directory. They resolve here only through the release's data
  # symlinks, so any other host fails to open them. Their target under the
  # shared data directory is the same on every host that mounts it. A path that
  # does not exist yet, such as an output file or a work directory, resolves
  # through its nearest existing ancestor. Through the parent alone was not
  # enough: `rake variants:ingest` names `data/uploads/<job>/norm` before the job's
  # directory exists, the path went out as the release path, and the pipeline
  # host wrote its normalization into its own copy of the release, where Rails
  # never saw it. A path with no existing ancestor but `/` comes back unchanged.
  def self.portable_path(path)
    return path if path.blank?

    missing = []
    current = path.to_s
    until File.exist?(current)
      parent = File.dirname(current)
      return path if parent == current

      missing.unshift(File.basename(current))
      current = parent
    end
    return path if current == "/" && missing.any?

    File.join(File.realpath(current), *missing)
  rescue Errno::ENOENT, Errno::ENOTDIR
    path
  end

  def self.secret
    ENV.fetch("BIO_SERVICE_SECRET", "change-me-in-production-and-share-with-rails")
  end

  # `url` lets a family of endpoints live on another host: annotation behind
  # VARIANT_ANNOTATION_URL, the batch pipelines behind BIO_SERVICE_PIPELINE_URL.
  # Every other call keeps BIO_SERVICE_URL.
  #
  # `timeout: nil` waits for the answer however long the bioservice takes.
  # Faraday leaves an unset timeout to Net::HTTP, whose default is 60 seconds,
  # so the read timeout is cleared on the adapter itself.
  def self.connection(timeout: DEFAULT_TIMEOUT, url: base_url)
    Faraday.new(url: url) do |f|
      f.request :json
      f.response :json, content_type: /\bjson$/
      f.options.timeout      = timeout
      f.options.open_timeout = 15
      f.adapter(:net_http) { |http| http.read_timeout = nil } if timeout.nil?
    end
  end

  def self.post(path, payload, timeout: DEFAULT_TIMEOUT, url: base_url)
    conn = connection(timeout: timeout, url: url)
    response = retrying_refused_connections do
      conn.post(path) do |req|
        req.headers["X-Bio-Service-Secret"] = secret
        req.headers["Content-Type"] = "application/json"
        req.body = payload.to_json
      end
    end
    raise http_error(response) unless response.success?

    response.body.is_a?(Hash) ? response.body : JSON.parse(response.body.to_s)
  rescue Faraday::TimeoutError => e
    raise TimedOut.new("Bio service timed out: #{e.message}")
  rescue Faraday::ConnectionFailed => e
    raise Unavailable.new("Bio service unavailable: #{e.message}")
  end

  def self.get(path, timeout: LOOKUP_TIMEOUT, url: base_url)
    conn = connection(timeout: timeout, url: url)
    response = retrying_refused_connections do
      conn.get(path) do |req|
        req.headers["X-Bio-Service-Secret"] = secret
      end
    end
    raise http_error(response) unless response.success?

    response.body.is_a?(Hash) ? response.body : JSON.parse(response.body.to_s)
  rescue Faraday::TimeoutError => e
    raise TimedOut.new("Bio service timed out: #{e.message}")
  rescue Faraday::ConnectionFailed => e
    raise Unavailable.new("Bio service unavailable: #{e.message}")
  end

  # A refused connection never reached the bioservice, so asking again cannot
  # repeat any of its work. The usual cause is a deploy or an administrator
  # restarting it, which takes seconds. A Sidekiq job waits for it, up to
  # REFUSED_CONNECTION_WAIT seconds, instead of spending its retry or failing
  # the submission; a page someone is waiting on is answered at once.
  # Anything else that goes wrong with the connection is raised as before:
  # once a request may have reached the service, repeating it is not safe.
  REFUSED_CONNECTION_WAIT = 180
  NEVER_CONNECTED = [ Errno::ECONNREFUSED, Errno::EHOSTUNREACH, Errno::ENETUNREACH ].freeze

  def self.retrying_refused_connections(wait: refused_connection_wait, sleeper: method(:sleep))
    waited = 0
    delay = 2
    begin
      yield
    rescue Faraday::ConnectionFailed => e
      raise unless NEVER_CONNECTED.any? { |klass| e.wrapped_exception.is_a?(klass) } && waited + delay <= wait

      Rails.logger.warn("Bio service refused the connection (#{e.message}); trying again in #{delay} s")
      sleeper.call(delay)
      waited += delay
      delay = [ delay * 2, 30 ].min
      retry
    end
  end

  def self.refused_connection_wait
    Sidekiq.server? ? REFUSED_CONNECTION_WAIT : 0
  end
  private_class_method :refused_connection_wait

  def self.http_error(response)
    detail = response.body["detail"] if response.body.is_a?(Hash)
    Error.new("HTTP #{response.status}: #{response.body.to_s.truncate(500)}",
              status: response.status, detail: detail)
  end
  private_class_method :http_error
end
