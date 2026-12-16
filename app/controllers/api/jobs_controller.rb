class Api::JobsController < Api::BaseController
  include VariantSubmissionParams

  # The submission endpoints are public but rate-limited per client network.
  # The DB-backed guard stores only a keyed IP fingerprint and remains available
  # if Redis is unavailable. See docs/SECURITY.md. Reference genomes are built
  # by EUGLID's maintainers, so a reference build is admin-only.
  before_action :require_admin!, only: %i[index create_reference]
  before_action :throttle_job_creation!, only: %i[create_file create_eukaryote_file]

  # Something wrong with the file the submitter sent, not with the server. The
  # message is written for them and names nothing but their own upload, so it is
  # returned as-is with a 422; every other failure stays a generic 500. The same
  # class as UploadArchive's, which takes genomes and VCFs out of ZIPs.
  UploadRejected = UploadArchive::Rejected

  # The submissions list is a browsing surface, not an export. Deep paging into
  # your own history is a feature nobody has asked for yet.
  MAX_MINE = 50

  # GET /api/jobs
  def index
    limit = params.fetch(:limit, 100).to_i.clamp(1, 100)
    jobs = Job.recent.limit(limit)
    jobs = jobs.where(status: params[:status]) if params[:status].present?

    render json: {
      total: jobs.size,
      # error_detail only here, behind require_admin!: it is the raw diagnostic,
      # and job_json is also what a job's owner receives.
      jobs: jobs.map { |j| job_json(j).merge(error_detail: j.error_detail) }
    }
  end

  # GET /api/jobs/mine
  #
  # Your own submissions, so leaving the status page is not the same as losing
  # the job. Two sources, unioned: jobs bound to your account, and jobs bound to
  # this browser's claim token. Never `submitter_key` — that is an IP bucket, and
  # listing by it would show every visitor behind one NAT each other's uploads.
  #
  # `digest` and not `digest!`: a visitor who has never submitted owns nothing,
  # and asking the question must not mint them a cookie.
  def mine
    protect_job_response!
    jobs = own_jobs.recent.limit(MAX_MINE)
    render json: {
      total: jobs.size,
      active: jobs.count { |job| job.active? },
      jobs: jobs.map { |job| job_summary_json(job) }
    }
  end

  # DELETE /api/jobs/mine
  #
  # "Forget my submissions on this browser." Drops the cookie; the jobs and their
  # data are untouched, which is what the control honestly does — say so in the UI
  # rather than implying a deletion.
  def forget
    job_claim.forget!
    job_link_access.forget!
    head :no_content
  end

  # GET /api/jobs/:id
  def show
    job = Job.find_by(job_id: params[:id])
    return unless authorize_job_read!(job)

    render json: job_json(job)
  end

  # POST /api/jobs/reference
  # Admin-only. Visitors open a built genome at /genome/:accession; one that is
  # not built shows its status there instead of being offered for building.
  def create_reference
    accession = params[:accession].to_s.strip.upcase
    species_id = params[:species_id]

    return render_error("accession is required") if accession.blank?

    unless accession.match?(/\A(?:GCF|GCA)_\d{9}\.\d+\z/)
      return render_error("Invalid accession format. Expected GCF_#########.# or GCA_#########.#")
    end

    existing = Genome.find_by(accession_number: accession)

    if existing&.status == GenomeSuppression::STATUS
      replacement = existing.superseded_by.presence
      return render_error("#{accession} has been retired#{"; use #{replacement} instead" if replacement}",
                          status: :unprocessable_entity)
    end

    if existing&.status == "complete"
      job = create_job!(
        job_type: :reference,
        reference_accession: accession,
        reference_species_id: species_id
      )
      job.update!(
        status: :completed,
        progress: 100,
        current_step: "Reference genome loaded from database",
        completed_at: Time.current
      )
      return render json: job_json(job).merge(message: "Genome found in database - ready immediately"),
                    status: :created
    end

    if existing&.status == "building"
      return render json: { error: "Genome #{accession} is currently being built. Please wait." },
                    status: :conflict
    end

    job = create_job!(
      job_type: :reference,
      reference_accession: accession,
      reference_species_id: species_id
    )
    job.update!(status: :queued, current_step: "Queued for genome building")
    ReferenceGenomeJob.perform_async(job.job_id)

    render json: job_json(job).merge(message: "Job queued for processing"),
           status: :created
  end

  # POST /api/jobs/file
  # Handles both FASTA-genome uploads and VCF uploads. The type is inferred
  # from which parameter key was sent and from the file extension — NOT from
  # the browser-supplied Content-Type (which can be "text/vcard" for .vcf on
  # some operating systems).
  def create_file
    job = nil
    job_dir = nil
    enqueued = false
    genome_file = params[:genome_file]
    vcf_file    = params[:selected_file]

    # A FASTA submission may name an NCBI assembly instead of sending one.
    if params[:genome_accession].present?
      if params.keys.any? { |key| key.to_s.match?(/_files?\z/) && params[key].present? }
        return render_error("Give either a genome file or an NCBI accession, not both")
      end
      return create_from_accession(params[:genome_accession])
    end

    # A trio may arrive as three separately-called per-sample VCFs instead of one
    # merged file. That is the common shape for benchmark and many clinical
    # pipelines, and accepting it means we do the merge ourselves and therefore
    # KNOW the run is not jointly called, rather than taking the submitter's word.
    trio_files, trio_error = parsed_trio_files
    return render_error(trio_error) if trio_error

    if trio_files.any?
      if genome_file.present? || vcf_file.present?
        return render_error("Provide either a single file or the three trio files, not both")
      end
    elsif genome_file.blank? && vcf_file.blank?
      return render_error("genome_file or selected_file is required")
    end
    if genome_file.present? && vcf_file.present?
      return render_error("Provide only ONE of genome_file or selected_file")
    end
    if genome_file.blank? && !data_use_confirmed?
      return render_error(DATA_USE_UNCONFIRMED, status: :unprocessable_content)
    end

    # Copy-number and structural-variant VCFs that join the run: one list beside a
    # single file, one per person beside a trio's three.
    structural = {}
    (trio_files.any? ? trio_files.map { |slot| slot[:role] } : [ :single ]).each do |slot|
      key = slot == :single ? :structural_files : :"#{slot}_structural_files"
      uploads, error = structural_uploads(key)
      return render_error(error) if error
      structural[slot] = uploads
    end

    # A separate chrM VCF, one beside each main file, joined to it by the
    # normalizer (pipelines/vcf_normalize.py) before anything else.
    mitochondrial = {}
    (trio_files.any? ? trio_files.map { |slot| slot[:role] } : [ :single ]).each do |slot|
      key = slot == :single ? :mitochondrial_file : :"#{slot}_mitochondrial_file"
      upload, error = mitochondrial_upload(key)
      return render_error(error) if error
      mitochondrial[slot] = upload if upload
    end
    companions = structural.values.flatten + mitochondrial.values

    variant_uploads = trio_files.any? ? trio_files.map { |slot| slot[:upload] } : Array(vcf_file.presence)
    variant_uploads += companions
    if (too_large = VcfUploadPolicy.too_large_message(variant_uploads.map(&:size)))
      return render_error(too_large, status: :content_too_large)
    end

    if (plain = trio_files.map { |slot| slot[:upload] }.find { |upload| !compressed_upload?(upload) })
      return render_error(uncompressed_vcf_message(plain), status: :unprocessable_content)
    end
    # Checked before a job exists: the trio path's own rescue would turn a
    # rejected companion into a generic error.
    if (problem = companions.lazy.filter_map { |upload| companion_problem(upload) }.first)
      return render_error(problem, status: :unprocessable_content)
    end

    return create_trio_from_files(trio_files, structural, mitochondrial) if trio_files.any?

    uploaded = genome_file || vcf_file
    is_vcf   = vcf_file.present?
    if is_vcf && annotated_table_upload?(uploaded)
      return render_error(ANNOTATED_TABLES_REFUSED, status: :unprocessable_content)
    end

    native_only = { "source_build" => params[:source_build].present?,
                    "structural_files" => structural[:single].any?,
                    "mitochondrial_file" => mitochondrial.key?(:single),
                    "pedigree_file" => params[:pedigree_file].present?,
                    "sample_sex" => params[:sample_sex].present?,
                    "sample_affected" => params[:sample_affected].present? }.select { |_, given| given }.keys
    if native_only.any? && !is_vcf
      return render_error("#{native_only.join(', ')} apply only to a human VCF upload")
    end

    unless valid_upload_extension?(uploaded, is_vcf: is_vcf)
      return render_error(
        is_vcf ?
          "Invalid variant file. VCFs are accepted compressed only: .vcf.gz (bgzip or gzip) or a .zip " \
          "holding one VCF." :
          "Invalid genome file. Genomes are accepted compressed only: gzip (.fa.gz, .fna.gz) or a .zip " \
          "such as an NCBI datasets download."
      )
    end
    unless compressed_upload?(uploaded)
      return render_error(is_vcf ? uncompressed_vcf_message(uploaded) : uncompressed_genome_message(uploaded),
                          status: :unprocessable_content)
    end

    if genome_file.present? && (params[:rnaseq_file].present? || params[:protein_file].present?)
      return render_error("FASTA submissions accept genome sequence only; RNA-seq and protein evidence are not supported")
    end

    pedigree_roles, roles_error = is_vcf ? parsed_pedigree_roles : [ {}, nil ]
    return render_error(roles_error) if roles_error

    filter_template, template_error = parsed_filter_template
    return render_error(template_error) if template_error

    phenotype_terms, phenotype_error = parsed_phenotype_terms
    return render_error(phenotype_error) if phenotype_error

    source_build, build_error = is_vcf ? parsed_source_build : [ nil, nil ]
    return render_error(build_error) if build_error

    pedigree, pedigree_error = is_vcf ? parsed_sample_pedigree : [ {}, nil ]
    return render_error(pedigree_error) if pedigree_error

    job_type = is_vcf ? :vcf_file : :file
    job_attrs = {
      genome_filename: uploaded.original_filename,
      pedigree_roles: pedigree_roles,
      pedigree: pedigree,
      source_build: source_build,
      filter_template: filter_template,
      phenotype_terms: phenotype_terms,
      joint_called: is_vcf ? parsed_joint_called : nil,
      helixer_opt_out: !is_vcf && helixer_opt_out?
    }
    # A sample's companions are part of its stored run only if it had them; with
    # any companion the submission runs in full.
    input_sample = companions.empty? ? SampleReplay.input_sample(uploaded, job_type: job_type) : nil
    if input_sample && (stored = SampleReplay.replayable(input_sample, job_type: job_type, attrs: job_attrs))
      job = SampleReplay.start!(create_job!(job_type: job_type, **job_attrs), stored)
      enqueued = true
      return render json: job_json(job), status: :created
    end

    job = create_job!(job_type: job_type, input_sample: input_sample, **job_attrs)

    job_dir = JobArtifacts.uploads_root.join(job.job_id)
    FileUtils.mkdir_p(job_dir)

    save_path = is_vcf ? save_vcf_file(uploaded, job_dir) : save_genome_file(uploaded, job_dir)
    structural_saved = structural[:single].each_with_index.map do |upload, index|
      { "path" => save_companion_file(upload, job_dir, basename: "structural#{index}").to_s,
        "filename" => upload.original_filename }
    end
    mitochondrial_saved = mitochondrial[:single]&.then do |upload|
      { "path" => save_companion_file(upload, job_dir, basename: "mitochondrial").to_s,
        "filename" => upload.original_filename }
    end

    job.update!(genome_file_path: save_path.to_s, structural_files: structural_saved,
                mitochondrial_file: mitochondrial_saved)

    # Only the browser upload form sends `precheck`: the bioservice then streams
    # the scan statistics for the status page and hands back the whole ranking,
    # which ReferenceSelection stores before selecting the top reference. Rake
    # tasks, the JSON API and specs leave the selection to the bioservice.
    gated = !is_vcf && ActiveModel::Type::Boolean.new.cast(params[:precheck])
    job.update!(status: :queued, current_step: "Queued for processing",
                precheck_state: gated ? Job::PRECHECK_SCANNING : Job::PRECHECK_NONE)

    if is_vcf
      # Every variant upload has one canonical path: the VCF is normalized and
      # annotated before inheritance/filtering. The legacy VcfUploadJob remains
      # loadable for old Sidekiq payloads during the transition, but no new
      # request enqueues it.
      VariantIngestJob.perform_async(job.job_id)
    else
      # Real FASTA pipeline: the bioservice scans the upload, sourmash-ranks it
      # against pre-built reference signatures, and either pauses for the user
      # to pick one (gated) or takes the best. There is no de novo annotation
      # to fall back to. The bundled example_genome.fna is byte-identical to the seeded yeast reference
      # (GCF_000146045.2), so it matches naturally.
      SubmissionRunReceipt.event(job, "matching_enqueued")
      FileAnnotationJob.perform_async(job.job_id)
    end
    # From here the job belongs to a worker, not to this method — a later failure
    # (a render error, say) must not delete a row something is already processing.
    enqueued = true

    render json: job_json(job), status: :created

  rescue UploadRejected => e
    Rails.logger.info("create_file rejected upload: #{e.message}")
    render_error(e.message, status: :unprocessable_content)
  rescue => e
    # The detail stays in the log; the client gets a generic message. This endpoint
    # is unauthenticated, so an exception string here would hand an anonymous caller
    # internals (adapter errors, paths, column names).
    Rails.logger.error("create_file failed: #{e.class}: #{e.message}\n#{e.backtrace.first(10).join("\n")}")
    render json: { error: "Unable to create the job. Please try again or contact an administrator." },
           status: :internal_server_error
  ensure
    # Cleanup lives here, not in the rescue, because `rescue => e` catches only
    # StandardError. A ScriptError — a LoadError from a missing library, say —
    # sails past it, and cleanup that only ran in the rescue would leave the
    # half-created Job row and its upload directory orphaned on every attempt.
    # Deliberately not `rescue Exception`: a non-StandardError should still reach
    # the framework as a 500 and stay loud. It just must not leak state on the way.
    cleanup_failed_creation(job, job_dir) unless enqueued
  end

  # Explicit route: a non-human file must never enter the GRCh38 ingester.
  def create_eukaryote_file
    job = nil
    enqueued = false
    bundle = VariantReferenceBundle.find_by(id: params[:reference_bundle_id])
    return render_error("Select a reference prepared for variant annotation") unless bundle&.available?
    uploaded = params[:selected_file]
    unless uploaded.respond_to?(:original_filename) &&
           VCF_EXTENSIONS.any? { |ext| uploaded.original_filename.to_s.downcase.end_with?(ext) }
      return render_error("Upload the VCF compressed: .vcf.gz (bgzip or gzip) or a .zip holding one VCF")
    end
    return render_error("Choose a nonempty VCF file") if uploaded.size.zero?
    return render_error(uncompressed_vcf_message(uploaded), status: :unprocessable_content) unless compressed_upload?(uploaded)
    if (too_large = VcfUploadPolicy.too_large_message([ uploaded.size ]))
      return render_error(too_large, status: :content_too_large)
    end
    sources = params.fetch(:sources, [])
    known = bundle.metadata.fetch("sources", []).map { |source| source.fetch("name") }
    unless sources.is_a?(Array) && sources.all? { |source| source.is_a?(String) } && (sources - known).empty?
      return render_error("Select annotation sources available for this reference")
    end
    job_attrs = { genome_filename: uploaded.original_filename, reference_accession: bundle.assembly_accession,
                  variant_reference_bundle: bundle, eukaryote_options: { sources: sources.uniq.sort } }
    input_sample = SampleReplay.input_sample(uploaded, job_type: :eukaryote_vcf)
    if input_sample && (stored = SampleReplay.replayable(input_sample, job_type: :eukaryote_vcf, attrs: job_attrs))
      job = SampleReplay.start!(create_job!(job_type: :eukaryote_vcf, **job_attrs), stored)
      enqueued = true
      return render json: job_json(job), status: :created
    end
    job = create_job!(job_type: :eukaryote_vcf, input_sample: input_sample, **job_attrs)
    job_dir = JobArtifacts.uploads_root.join(job.job_id)
    FileUtils.mkdir_p(job_dir)
    path = save_vcf_file(uploaded, job_dir)
    job.update!(genome_file_path: path.to_s, status: :queued, current_step: "Queued for eukaryote variant annotation")
    EukaryoteVcfJob.perform_async(job.job_id)
    enqueued = true
    render json: job_json(job), status: :created
  rescue UploadRejected => e
    Rails.logger.info("create_eukaryote_file rejected upload: #{e.message}")
    render_error(e.message, status: :unprocessable_content)
  rescue => e
    Rails.logger.error("Eukaryote upload failed: #{e.class}: #{e.message}")
    render_error("Unable to create the submission. Please try again.", status: :internal_server_error)
  ensure
    unless enqueued
      cleanup_failed_creation(job, defined?(job_dir) ? job_dir : nil)
    end
  end

  # POST /api/jobs/:id/cancel
  #
  # Discards a submission the user doesn't want to proceed with, removing the
  # upload from disk so an abandoned multi-GB FASTA doesn't linger.
  def cancel
    job = Job.find_by(job_id: params[:id])
    return render_not_found("Job") unless job
    return unless authorize_job_action!(job)

    # A replay's row is complete from the start; cancelling while its stages
    # play stops it opening the stored run.
    if SampleReplay.replaying?(job)
      job.update!(status: :cancelled, current_step: "Cancelled by user", completed_at: Time.current)
      return render json: job_json(job)
    end

    if job.status.in?(%w[completed failed cancelled])
      return render json: { error: "Job has already finished", status: job.status },
                    status: :conflict
    end

    job.update!(
      status: :cancelled,
      precheck_state: Job::PRECHECK_DECLINED,
      current_step: "Cancelled by user",
      completed_at: Time.current
    )
    # A comparison on the pipeline host, and a Helixer prediction on the GPU
    # host, are stopped there first; the files go once both have stopped
    # (ReferenceComparisonCancelJob, HelixerCancelJob).
    comparison_running = job.file? && job.comparison_status == "running"
    helixer_running = job.helixer_prediction&.active?
    if comparison_running
      ReferenceComparisonCancelJob.perform_async(job.job_id)
    else
      HelixerPrediction.comparison_released!(job)
    end
    HelixerCancelJob.perform_async(job.job_id) if helixer_running
    JobArtifacts.remove!(job) unless comparison_running || helixer_running

    render json: job_json(job)
  end

  # POST /api/jobs/clear-queued
  #
  # Admin-only (see require_admin! above). Removes every queued job AND its
  # on-disk upload directory, so clearing the queue doesn't orphan multi-hundred
  # -MB uploads under data/uploads/ (a plain delete_all would leak them).
  def clear_queued
    jobs  = Job.where(status: :queued)
    count = jobs.count
    jobs.find_each { |job| JobArtifacts.remove!(job) }
    jobs.delete_all
    render json: { message: "Cleared #{count} queued jobs" }
  end

  private

  # Per-client abuse guard for the (unauthenticated) job-creation endpoints. Caps
  # both in-flight jobs and the short-term submission rate, so a stuck/duplicate
  # submit — or a script POSTing directly, bypassing the frontend's disabled
  # button — cannot spawn unbounded jobs and fill the data disk. Tunable via the
  # constants below; see docs/SECURITY.md.
  MAX_ACTIVE_JOBS_PER_IP = ENV.fetch("MAX_ACTIVE_JOBS_PER_IP", 5).to_i.clamp(1, 100)
  MAX_JOBS_PER_WINDOW    = ENV.fetch("MAX_JOBS_PER_WINDOW", 10).to_i.clamp(1, 1_000)
  RATE_WINDOW            = ENV.fetch("JOB_RATE_WINDOW_SECONDS", 60).to_i.clamp(1, 86_400).seconds

  def throttle_job_creation!
    key = submitter_key

    active = Job.active.where(submitter_key: key).count
    if active >= MAX_ACTIVE_JOBS_PER_IP
      return render json: {
        error: "You have too many jobs in progress (#{active}). Please wait for them to finish before submitting more."
      }, status: :too_many_requests
    end

    recent = Job.where(submitter_key: key).where(created_at: RATE_WINDOW.ago..).count
    if recent >= MAX_JOBS_PER_WINDOW
      render json: {
        error: "Submission rate limit reached. Please wait a minute and try again."
      }, status: :too_many_requests
    end
  end

  # Guard for the state-changing job endpoint (#cancel).
  #
  # Same ownership predicate as every read (see JobAuthorization), but a 403
  # rather than a 404: the caller already had to obtain the id to act on it, and
  # "not yours" is the more useful answer than pretending the job is missing.
  def authorize_job_action!(job)
    return true if authorized_to_manage_job?(job)

    render json: { error: "Not authorized for this job" }, status: :forbidden
    false
  end

  # Genomes and VCFs are accepted compressed only (since 2026-11-25): gzip/BGZF,
  # or a ZIP from which save_genome_file / save_vcf_file extract the one FASTA or
  # VCF inside. That day a 964 MB plain VCF was uploaded; bgzipped it is 100 MB.
  # The name is checked here for a friendly answer; compressed_upload? checks the
  # bytes before a job exists.
  GENOME_EXTENSIONS = %w[.gz .gzip .zip].freeze
  VCF_EXTENSIONS    = COMPRESSED_VCF_EXTENSIONS
  # Annotated variant tables (a TCAG ANNOVAR TSV and the like) are not accepted
  # since 26 November 2026: they carry no VCF, so Exomiser, runs of homozygosity
  # and the annotated VCF export cannot run on them. Runs already ingested from a
  # table still open (AnnotatedTableIngester and job_type annotated_table stay).
  ANNOTATED_TABLE_EXTENSIONS = %w[.tsv .tsv.gz .tsv.gzip .txt .txt.gz].freeze
  ANNOTATED_TABLES_REFUSED = "Annotated variant tables (.tsv, .txt) are not accepted. Upload the VCF they were " \
                             "made from, compressed (.vcf.gz, or a .zip holding one VCF).".freeze
  def valid_upload_extension?(uploaded, is_vcf:)
    name = uploaded.original_filename.to_s.downcase
    allowed = is_vcf ? VCF_EXTENSIONS : GENOME_EXTENSIONS
    allowed.any? { |ext| name.end_with?(ext) }
  end

  # A variant upload whose name marks it an annotated table rather than a VCF,
  # which create_file refuses.
  def annotated_table_upload?(uploaded)
    name = uploaded.original_filename.to_s.downcase
    ANNOTATED_TABLE_EXTENSIONS.any? { |ext| name.end_with?(ext) }
  end

  def cleanup_failed_creation(job, job_dir)
    if job_dir.present?
      roots = JobArtifacts.upload_roots
      candidate = Pathname.new(job_dir).expand_path
      FileUtils.rm_rf(candidate) if roots.include?(candidate.parent) && candidate.basename.to_s == job&.job_id
    end
    job&.destroy
  rescue => cleanup_error
    Rails.logger.error("create_file cleanup failed: #{cleanup_error.class}: #{cleanup_error.message}")
  end

  # A FASTA submission naming an NCBI assembly accession instead of uploading a
  # file. Only the accession is recorded here, so the request returns at once:
  # FileAnnotationJob downloads the assembly first (GenomeAccessionFetch), and an
  # accession NCBI does not have fails the job in words on its status page.
  def create_from_accession(text)
    job = nil
    enqueued = false
    accession = GenomeAccessionFetch.normalize(text)
    unless GenomeAccessionFetch.valid?(accession)
      return render_error("“#{text.to_s.strip.truncate(40)}” is not an NCBI assembly accession. Give one such as " \
                          "GCF_000146045.2: GCF_ or GCA_, nine digits, a dot and the version.",
                          status: :unprocessable_content)
    end
    vcf_only = %w[source_build pedigree_roles pedigree sample_sex sample_affected filter_template phenotype_terms
                  joint_called].select { |key| params[key].present? }
    if vcf_only.any?
      return render_error("#{vcf_only.join(', ')} apply only to a human VCF upload")
    end

    job = create_job!(job_type: :file, genome_filename: accession, genome_accession: accession,
                      helixer_opt_out: helixer_opt_out?)
    # Made now so the receipt has somewhere to go; the download lands here too.
    FileUtils.mkdir_p(JobArtifacts.uploads_root.join(job.job_id))
    gated = ActiveModel::Type::Boolean.new.cast(params[:precheck])
    job.update!(status: :queued, current_step: "Queued for processing",
                precheck_state: gated ? Job::PRECHECK_SCANNING : Job::PRECHECK_NONE)
    SubmissionRunReceipt.event(job, "matching_enqueued")
    FileAnnotationJob.perform_async(job.job_id)
    enqueued = true

    render json: job_json(job), status: :created
  rescue => e
    Rails.logger.error("create_from_accession failed: #{e.class}: #{e.message}\n#{e.backtrace.first(10).join("\n")}")
    render json: { error: "Unable to create the job. Please try again or contact an administrator." },
           status: :internal_server_error
  ensure
    cleanup_failed_creation(job, job && JobArtifacts.uploads_root.join(job.job_id)) unless enqueued
  end

  # The FASTA form's "Don't send my genome to Hugging Face"
  # (HelixerPrediction.start!). Anything but an explicit no counts as a yes.
  def helixer_opt_out?
    ActiveModel::Type::Boolean.new.cast(params[:helixer_opt_out]) || false
  end

  # Submitter-declared pedigree: {"<vcf sample name>" => "proband"|"mother"|...}.
  # Accepted either as nested params (`sample_roles[HG005]=proband`) or as a JSON
  # string, because the upload form posts multipart/form-data.
  #
  # This is the only way a web submission can become a trio. Sample ids are never
  # inferred into roles beyond StudyDesignResolver's explicit TCAG-style hints, so
  # without a declaration a GIAB-named trio ingests as an unrelated cohort and
  # every inheritance-dependent filter goes unevaluated.
  #
  # Returns [roles_hash, error_message]; the error is non-nil only for input the
  # submitter can fix.
  # Three separately-called per-sample VCFs. The files are saved side by side and
  # recorded on the job; VariantIngestJob merges them with TrioMerger before ingest.
  #
  # joint_called is forced false and never read from the request here. It is not a
  # claim the submitter is making — it is a fact about what we are about to do, and
  # merging separately-called files can only ever produce a non-joint-called run.
  #
  # Each person's entry in source_files also carries their sex, affected status
  # and copy-number/structural files. The phenotype and the named cascade are
  # read as for a single file: the trio path dropped both, so a trio's HPO terms
  # were typed into the form and never reached the run.
  def create_trio_from_files(trio_files, structural = {}, mitochondrial = {})
    filter_template, template_error = parsed_filter_template
    return render_error(template_error) if template_error

    phenotype_terms, phenotype_error = parsed_phenotype_terms
    return render_error(phenotype_error) if phenotype_error

    source_build, build_error = parsed_source_build
    return render_error(build_error) if build_error

    people, people_error = parsed_trio_people
    return render_error(people_error) if people_error

    job = create_job!(
      job_type: :vcf_file,
      genome_filename: trio_files.map { |f| f[:upload].original_filename }.join(" + "),
      pedigree_roles: {},
      joint_called: false,
      filter_template: filter_template,
      phenotype_terms: phenotype_terms,
      source_build: source_build
    )
    job_dir = JobArtifacts.uploads_root.join(job.job_id)
    FileUtils.mkdir_p(job_dir)

    sources = trio_files.map do |slot|
      role = slot[:role]
      path = save_vcf_file(slot[:upload], job_dir, basename: role)
      companions = Array(structural[role]).each_with_index.map do |upload, index|
        { "path" => save_companion_file(upload, job_dir, basename: "#{role}_structural#{index}").to_s,
          "filename" => upload.original_filename }
      end
      mito = mitochondrial[role]&.then do |upload|
        { "mitochondrial" => { "path" => save_companion_file(upload, job_dir, basename: "#{role}_mitochondrial").to_s,
                               "filename" => upload.original_filename } }
      end
      { "role" => role, "path" => path.to_s, "filename" => slot[:upload].original_filename,
        "structural" => companions, **(mito || {}), **people.fetch(role, {}) }
    end

    # genome_file_path stays nil until the merge produces one: pointing it at a
    # per-sample input would make a retry ingest one third of the trio.
    job.update!(source_files: sources, status: :queued,
                current_step: "Queued for processing",
                precheck_state: Job::PRECHECK_NONE)
    VariantIngestJob.perform_async(job.job_id)
    render json: job_json(job), status: :created
  rescue => e
    Rails.logger.error("create_trio_from_files failed: #{e.class}: #{e.message}")
    JobArtifacts.remove!(job) if job
    job&.destroy
    render json: { error: "Unable to create the job. Please try again or contact an administrator." },
           status: :internal_server_error
  end

  # A human VCF is accepted only with the submitter's statement that it is
  # de-identified and theirs to upload: the form's checkbox, or the same parameter
  # from a script. A genome can identify a person whatever the file is called, so
  # the statement is asked for and never assumed. Checked before anything is stored.
  DATA_USE_UNCONFIRMED = "Confirm that the VCF is de-identified and that you have permission to upload it: " \
                         "tick the box on the form, or send data_use_confirmed=true.".freeze
  def data_use_confirmed?
    ActiveModel::Type::Boolean.new.cast(params[:data_use_confirmed]) == true
  end

  # Whether the submitter says the samples were called together. Absent means
  # "not stated", which is NOT the same as false: the ingester distinguishes
  # :unset (infer) from an explicit false, and only an explicit answer should
  # override the inference.
  #
  # This matters more than it looks. A jointly-called VCF lets a parent's 0/0
  # count as evidence of hom-ref; a merge of separately-called files does not,
  # because absence there is silence rather than a reference call. On the GIAB
  # trio the same variants give 10 confident de novo calls when the run is flagged
  # not-joint-called, and around 1,896 when it is not — so guessing wrong here
  # over-claims de novo by two orders of magnitude.
  def parsed_joint_called
    raw = params[:joint_called]
    return nil if raw.blank?
    ActiveModel::Type::Boolean.new.cast(raw)
  end

  # The three per-sample slots of a split trio submission. Returns
  # [[{ upload:, role: }], error]; an empty list means this is not a split trio.
  #
  # Partial submissions are rejected rather than silently treated as a cohort:
  # someone who filled two of three slots meant to submit a trio, and quietly
  # ingesting a duo would give them inheritance results for a pedigree they did
  # not describe.
  TRIO_SLOTS = { proband_file: Sample::PROBAND,
                 mother_file:  Sample::MOTHER,
                 father_file:  Sample::FATHER }.freeze

  def parsed_trio_files
    present = TRIO_SLOTS.filter_map { |param, role| [ params[param], role ] if params[param].present? }
    return [ [], nil ] if present.empty?

    if present.size < TRIO_SLOTS.size
      missing = TRIO_SLOTS.reject { |param, _| params[param].present? }.keys
      return [ nil, "A trio needs all three files; missing: #{missing.join(', ')}" ]
    end

    # VCFs only: an annotated table has no genotype columns for TrioMerger to merge.
    invalid = present.reject do |upload, _|
      name = upload.original_filename.to_s.downcase
      VCF_EXTENSIONS.any? { |ext| name.end_with?(ext) }
    end
    if invalid.any?
      return [ nil, "Invalid trio file(s): #{invalid.map { |u, _| u.original_filename }.join(', ')}. " \
                    "Allowed: .vcf.gz (bgzip or gzip) or a .zip holding one VCF" ]
    end

    [ present.map { |upload, role| { upload: upload, role: role } }, nil ]
  end

  # The cascade the submitter asked for, or nil for the default. Refused rather
  # than defaulted when unknown: silently filtering by a cascade nobody named, and
  # reporting the count as though the named methods had been applied, is the
  # failure mode this whole artifact is built to avoid.
  def parsed_filter_template
    name = params[:filter_template].presence
    return [ nil, nil ] if name.nil?
    return [ name, nil ] if FilterTemplates.names.include?(name)

    [ nil, "Unknown filter template #{name.inspect}. Known: #{FilterTemplates.names.join(', ')}." ]
  end

  # The proband's own HPO terms (F9/E3). Refused rather than silently dropped when
  # a term is not in the loaded ontology: a typo'd HP id that vanished on the way in
  # would leave the run scored against a phenotype the submitter believes they gave
  # and nobody ever used, and every downstream answer — PP4, ClinGen section 5 —
  # would look like a considered negative.
  def parsed_phenotype_terms
    raw = params[:phenotype_terms]
    return [ [], nil ] if raw.blank?

    list = (raw.is_a?(String) ? raw.split(/[,\s]+/) : Array(raw))
             .map { |t| t.to_s.strip.upcase }.reject(&:empty?).uniq
    return [ [], nil ] if list.empty?

    malformed = list.reject { |t| t.match?(/\AHP:\d{7}\z/) }
    return [ nil, "Not HPO term ids: #{malformed.join(', ')}. Expected HP:0001250." ] if malformed.any?

    known = ReferenceTerm.where(ontology: PhenotypeMatch::ONTOLOGY, term_id: list).pluck(:term_id)
    if known.empty? && !ReferenceTerm.where(ontology: PhenotypeMatch::ONTOLOGY).exists?
      return [ nil, "No HPO ontology is loaded on this server, so phenotype terms " \
                    "cannot be checked. Submit without them, or ask an administrator " \
                    "to run `rake annotations:load_knowledge SOURCES=hpo_terms`." ]
    end
    unknown = list - known
    return [ nil, "Unknown HPO term(s): #{unknown.join(', ')}." ] if unknown.any?

    [ list, nil ]
  end

  def parsed_pedigree_roles
    raw = params[:sample_roles]
    return [ {}, nil ] if raw.blank?

    raw = begin
      raw.is_a?(String) ? JSON.parse(raw) : raw.to_unsafe_h
    rescue JSON::ParserError
      return [ nil, "sample_roles must be a JSON object of {sample name => pedigree role}" ]
    end
    return [ nil, "sample_roles must be a JSON object of {sample name => pedigree role}" ] unless raw.is_a?(Hash)

    roles = raw.to_h { |name, role| [ name.to_s.strip, role.to_s.strip.downcase ] }
                .reject { |name, role| name.empty? || role.empty? }

    invalid = roles.values.uniq - Sample::PEDIGREE_ROLES
    if invalid.any?
      return [ nil, "Unknown pedigree role(s): #{invalid.join(', ')}. " \
                    "Allowed: #{Sample::PEDIGREE_ROLES.join(', ')}" ]
    end

    # Two mothers or two probands is a pedigree the inheritance model cannot mean
    # anything by; reject it here rather than letting StudyDesignResolver quietly
    # downgrade the whole run to `cohort`.
    [ Sample::PROBAND, Sample::MOTHER, Sample::FATHER ].each do |role|
      count = roles.values.count(role)
      return [ nil, "sample_roles declares #{count} samples as #{role}; at most one is allowed" ] if count > 1
    end

    [ roles, nil ]
  end

  def create_job!(job_type:, **attrs)
    Job.create!(
      job_id: "job_#{SecureRandom.hex(6)}",
      job_type: job_type,
      status: :pending,
      user_id: current_user&.id,
      # Mints the cookie if this browser has never submitted. Only here — a read
      # must never hand a token to someone who is merely browsing.
      claim_digest: job_claim.digest!,
      submitter_key: submitter_key,
      **attrs
    )
  end

  # The list needs enough to render a row and route a click, and nothing else.
  # job_json carries scan_stats and match_candidates, which are payloads a
  # submissions list has no use for.
  def job_summary_json(job)
    {
      job_id: job.job_id,
      job_type: job.job_type,
      status: job.status,
      active: job.active?,
      progress: job.progress,
      current_step: job.current_step,
      created_at: job.created_at&.iso8601,
      completed_at: job.completed_at&.iso8601,
      genome_filename: job.genome_filename,
      genome_accession: job.genome_accession,
      reference_accession: job.reference_accession,
      queue_ahead: SubmissionQueue.ahead(job),
      error_message: job.error_message,
      # So the list can say when a submission goes, rather than it just vanishing.
      # nil means nothing will remove it on a timer.
      expires_at: JobRetention.expires_at(job)&.iso8601
    }.merge(SampleReplay.view(job).slice(:status, :active, :progress, :current_step, :completed_at, :replay))
  end

  def job_json(job)
    {
      job_id: job.job_id,
      job_type: job.job_type,
      status: job.status,
      created_at: job.created_at&.iso8601,
      started_at: job.started_at&.iso8601,
      completed_at: job.completed_at&.iso8601,
      updated_at: job.updated_at&.iso8601,
      current_step: job.current_step,
      progress: job.progress,
      # Submissions ahead of this one while it waits for a worker that takes
      # one at a time; nil once it runs (SubmissionQueue).
      queue_ahead: SubmissionQueue.ahead(job),
      # What a waiting variant submission waits for, and an estimate; nil otherwise.
      queue_wait: SubmissionQueue.variant_wait(job),
      # The server's clock, so the status page times the job from the timestamps
      # above even when the visitor's clock is off.
      checked_at: Time.current.iso8601(3),
      reference_species_id: job.reference_species_id,
      reference_accession: job.reference_accession,
      annotation_mode: job.annotation_mode,
      genome_filename: job.genome_filename,
      genome_accession: job.genome_accession,
      rnaseq_filename: job.rnaseq_filename,
      result_accession: job.result_accession,
      error_message: job.error_message,
      # Track-A upload-vs-reference comparison (see ReferenceComparisonJob).
      similarity_score: job.similarity_score,
      comparison_status: job.comparison_status,
      comparison_error: job.comparison_error,
      comparison_ready: job.comparison_status == "completed",
      # Whether genes.json exists, so the results page can defer fetching the
      # (multi-megabyte) candidate list until the user opens it and still tell
      # older results apart from a failed fetch.
      candidate_genes_available: candidate_genes_available?(job),
      # Whether the upload's own map exists: results saved before comparisons
      # wrote one open on the comparison until `rake submissions:build_maps`.
      submission_map_available: submission_map_available?(job),
      # Helixer's de novo prediction: running, completed, not_needed, declined, unavailable,
      # failed or cancelled, with the reason and counts (HelixerPrediction); nil for
      # results from before it ran.
      helixer: job.helixer_prediction&.status_json,
      reference_genome: ReferenceGenomeSummary.for_job(job),
      # Reference selection (browser FASTA submissions only; "none" everywhere
      # else). `match_candidates` is the ranking the reference was selected
      # from, each with an `above_threshold` computed by the bioservice, which
      # owns actg_similarity_threshold — the threshold value itself
      # deliberately does not cross this boundary.
      precheck_state: job.precheck_state,
      scan_stats: job.scan_stats,
      match_candidates: job.match_candidates || [],
      # When the result is removed, so its page can say so beside the
      # downloads; nil for public examples and unfinished jobs.
      expires_at: JobRetention.expires_at(job)&.iso8601,
      # A sample submission that opens a stored run: which run, computed when.
      replay: nil
    }.merge(SampleReplay.view(job).except(:active))
  end

  def candidate_genes_available?(job)
    dir = JobArtifacts.upload_dir(job)
    dir.present? && File.size?(File.join(dir, "genes.json")).present?
  end

  def submission_map_available?(job)
    dir = JobArtifacts.upload_dir(job)
    dir.present? && File.size?(File.join(dir, "submission.cgview.json")).present?
  end

  # basename distinguishes the three inputs of a split trio submission, which land
  # in the same job directory and would otherwise overwrite one another.
  #
  # Stored by its bytes, not its name. Gzip/BGZF stays compressed: bcftools and the
  # canonical streaming ingesters read it directly, avoiding a second multi-GB
  # plain file and Ruby Zlib's multi-member truncation trap. A ZIP is an archive
  # those tools cannot read, so its one VCF is extracted. Plain text is refused.
  def save_vcf_file(uploaded, job_dir, basename: "variants")
    magic = uploaded_magic(uploaded)
    return extract_vcf_from_zip(uploaded, job_dir, basename) if zip_magic?(magic)

    raise UploadRejected, uncompressed_vcf_message(uploaded) unless magic.start_with?(GZIP_MAGIC)

    final_path = job_dir.join("#{basename}.vcf.gz")
    copy_uploaded_file(uploaded, final_path)
    final_path
  end

  GZIP_MAGIC = "\x1F\x8B".b

  # A copy-number/SV or chrM file: compressed, saved as a main VCF is, or plain
  # text, kept as `<basename>.vcf`. The normalizer reads both (a plain VCF from a
  # ZIP has always arrived that way).
  def save_companion_file(uploaded, job_dir, basename:)
    return save_vcf_file(uploaded, job_dir, basename: basename) if compressed_upload?(uploaded)

    final_path = job_dir.join("#{basename}.vcf")
    copy_uploaded_file(uploaded, final_path)
    final_path
  end

  # nil for a companion file that is compressed, or plain text that starts the
  # way every VCF must (VCF 4.x, section 1.4: the first line is ##fileformat).
  def companion_problem(uploaded)
    return nil if compressed_upload?(uploaded)

    io = uploaded.tempfile
    io.rewind
    head = io.read(16).to_s.b
    io.rewind
    return nil if head.start_with?("##fileformat=VCF")

    "#{uploaded.original_filename} is not a VCF: a plain-text VCF starts with ##fileformat=VCF, " \
      "and a compressed one with gzip or ZIP bytes."
  end

  # Whether the bytes are gzip/BGZF or ZIP, whatever the name says.
  def compressed_upload?(uploaded)
    magic = uploaded_magic(uploaded)
    magic.start_with?(GZIP_MAGIC) || zip_magic?(magic)
  end

  def uncompressed_vcf_message(uploaded)
    "#{uploaded.original_filename} is not compressed. VCFs are accepted compressed only: " \
      "bgzip or gzip it (.vcf.gz), or put it in a .zip, and upload it again."
  end

  # Says what a plain upload is, when it is recognisably not a FASTA at all.
  def uncompressed_genome_message(uploaded)
    io = uploaded.tempfile
    io.rewind
    head = io.read(64).to_s.b
    io.rewind
    problem = UploadArchive.fasta_problem(head)
    return problem if problem

    "This FASTA is not compressed. Genomes are accepted compressed only: gzip it (.fa.gz, .fna.gz), " \
      "or upload a .zip such as an NCBI datasets download."
  end

  ZIP_VCF_EXTENSIONS = %w[.vcf .vcf.gz .vcf.gzip .vcf.bgz].freeze

  # The one VCF in a ZIP, extracted under the same ceiling and partial-file rule
  # as a genome (UploadArchive.extract_entry!). Index files and macOS metadata beside it are
  # ignored; two VCFs are refused rather than guessed between.
  def extract_vcf_from_zip(uploaded, job_dir, basename)
    require "zip"

    name = uploaded.original_filename
    begin
      Zip::File.open(uploaded.tempfile.path.to_s) do |zip|
        candidates = zip.entries
                        .reject { |e| e.directory? || e.name.start_with?("__MACOSX") }
                        .select { |e| ZIP_VCF_EXTENSIONS.any? { |ext| e.name.downcase.end_with?(ext) } }
        raise UploadRejected, "No VCF (.vcf or .vcf.gz) was found inside #{name}." if candidates.empty?
        unless candidates.one?
          names = candidates.map { |e| File.basename(e.name) }.sort.join(", ")
          raise UploadRejected, "#{name} holds more than one VCF (#{names}). Put one VCF in each archive."
        end

        entry = candidates.first
        compressed = !entry.name.downcase.end_with?(".vcf")
        dest = job_dir.join("#{basename}#{compressed ? '.vcf.gz' : '.vcf'}")
        UploadArchive.extract_entry!(entry, dest, limit: VcfUploadPolicy.max_uncompressed_bytes,
                                     what: "The VCF in #{name}")
        if compressed && File.binread(dest, 2).to_s.b != GZIP_MAGIC
          FileUtils.rm_f(dest)
          raise UploadRejected, "#{File.basename(entry.name)} inside #{name} is named .gz but is not gzip-compressed."
        end
        dest
      end
    rescue Zip::Error
      raise UploadRejected, "#{name} could not be read as a ZIP archive. Check that the download finished and try again."
    end
  end

  # Store a FASTA according to its actual bytes, not its browser-provided name.
  # Gzip remains compressed to avoid expanding multi-GB assemblies on disk;
  # minimap2 and the bioservice readers consume it natively. ZIP is an archive,
  # not a stream format understood by those tools, so the genome entry is extracted
  # into the canonical job path (UploadArchive.select_genome_entry).
  def save_genome_file(uploaded, job_dir)
    magic = uploaded_magic(uploaded)

    final_path = if zip_magic?(magic)
      # Read in place: copying the archive onto the data volume first, only to
      # read it back, was a fifth of a ZIP upload's time.
      UploadArchive.extract_genome(uploaded.tempfile.path, job_dir)
    elsif magic.start_with?(GZIP_MAGIC)
      job_dir.join("genome.fasta.gz").tap { |path| copy_uploaded_file(uploaded, path) }
    else
      raise UploadRejected, uncompressed_genome_message(uploaded)
    end
    UploadArchive.reject_unless_fasta!(final_path)
    final_path
  end

  # Uploads are written in pieces this large. The data volume is a FUSE mount
  # (mergerfs), where small writes cost: on production, 1 GB took 6.5 s with
  # IO.copy_stream and 4.4 s in 8 MB pieces.
  COPY_CHUNK_BYTES = 8 * 1024 * 1024

  def uploaded_magic(uploaded)
    io = uploaded.tempfile
    position = io.pos
    io.rewind
    io.read(4).to_s.b
  ensure
    io.seek(position) if io && position
  end

  def zip_magic?(magic)
    [ "PK\x03\x04".b, "PK\x05\x06".b, "PK\x07\x08".b ].include?(magic)
  end

  def copy_uploaded_file(uploaded, destination)
    source = uploaded.tempfile
    source.rewind
    buffer = String.new(capacity: COPY_CHUNK_BYTES)
    File.open(destination, "wb") { |output| output.write(buffer) while source.read(COPY_CHUNK_BYTES, buffer) }
  end
end
