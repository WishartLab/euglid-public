# Ingests a submitted variant file into the canonical schema, then derives the
# analysis that stands on it: inheritance labels, then the filter cascade.
# Dispatches to the right producer by job_type: an annotated table (TCAG TSV) or a
# native VCF.
#
# Normalization and catalog annotation are not here. Both are the Python
# annotation service's work — it owns the reference FASTA, bcftools, and every
# on-disk catalog — and this job will call it between ingest and inheritance once
# that service exists. Ingest itself stays in Rails: it is pure parsing and bulk
# insert into tables ActiveRecord owns.
class VariantIngestJob
  # Annotation cannot happen at all — the service is down, or every catalog it
  # needs is missing. Distinct from an ordinary exception because a retry cannot
  # help: it is a configuration problem, not a transient one.
  class AnnotationUnavailable < StandardError; end
  # A cancel from the status page marks the job cancelled; this is the worker
  # noticing. Without it a cancelled whole genome ran on to the end, and a job
  # Sidekiq re-ran after a restart set itself back to running.
  class Cancelled < StandardError; end

  include Sidekiq::Job
  include SubmissionWorker
  sidekiq_options queue: :vcf_processing, retry: 1

  def perform(job_id, assembly_accession = nil)
    job = Job.find_by(job_id: job_id)
    return logger.error("Job #{job_id} not found") unless job
    return logger.info("Variant ingest #{job_id}: cancelled before it started") if job.cancelled?

    job.update!(status: :running, started_at: Time.current,
                current_step: "Checking annotation service", progress: 5)
    preflight!

    job.update!(current_step: "Ingesting variants", progress: 10)

    run = AnalysisRun.where(job_id: job.id).order(id: :desc).first
    if run && run.tool_versions.dig("_ingest", "status") != "complete"
      logger.warn("Variant ingest #{job_id}: discarding incomplete run #{run.id} before retry")
      run.destroy!
      run = nil
    end
    unless run
      run = if job.source_files.present?
              merge_and_ingest_trio!(job, assembly_accession)
      else
              ingest_single_file!(job, assembly_accession)
      end
    end
    logger.info("Variant ingest #{job_id}: run=#{run.id} design=#{run.study_design} " \
                "loaded=#{run.records_loaded} rejected=#{run.records_rejected}")

    stop_if_cancelled!(job)
    degraded = annotate!(job, run)
    # The evidence stages moved inside derive_analysis! — they run after the
    # cascade now, because they are scoped to the candidates it surfaces.
    analysis_error = derive_analysis!(job, run)
    analysis_error = [ degraded, analysis_error ].compact.join(" ").presence

    stop_if_cancelled!(job)
    job.update!(status: :completed, progress: 100, completed_at: Time.current,
                current_step: analysis_error ? "Ingest complete; analysis incomplete" : "Complete",
                error_message: analysis_error)
  rescue Cancelled, RemoteRunAnnotator::Stopped
    # The job already says cancelled, which is the whole answer; whatever the run
    # holds stays, as it does for any finished job.
    logger.info("Variant ingest #{job_id}: stopped, cancelled by user")
  rescue AnnotationUnavailable => e
    # Deliberately not re-raised. A Sidekiq retry would only repeat it against the
    # same unavailable catalogs, while the ingested run stays on disk for
    # `rake variants:annotate` once the service is fixed.
    # The submitter reads that it is on our side; which catalogs were missing, and
    # why, is for us.
    job&.update!(status: :failed, completed_at: Time.current,
                 current_step: "Annotation unavailable",
                 error_message: "Variant annotation is unavailable on our side right now, so this " \
                                "submission could not be annotated or filtered.",
                 error_detail: e.message.truncate(1000))
  rescue VariantTableIngester::UnrecognizedFormat => e
    job&.update!(status: :failed, completed_at: Time.current,
                 error_message: "Unrecognized variant file format: #{e.message}".truncate(1000))
  # Deliberately not re-raised, for the same reason AnnotationUnavailable is not:
  # a Sidekiq retry would re-read the identical header and reach the identical
  # conclusion. The message already tells the submitter what to do, and it is a
  # property of the file rather than of the attempt.
  rescue AssemblyGuard::WrongAssembly => e
    job&.update!(status: :failed, completed_at: Time.current,
                 current_step: "Wrong genome build",
                 error_message: e.message.truncate(1000))
  # Not re-raised either: a REF mismatch or an undeclared tag is in the file, and a
  # host without its GRCh38 reference stays without it, so a retry sends the same
  # request and is refused the same way.
  rescue VcfNormalizer::Refused => e
    job&.update!(status: :failed, completed_at: Time.current,
                 current_step: "Normalization refused",
                 error_message: e.message.truncate(1000))
  rescue => e
    record_unexpected!(job, e)
  end

  private

  # Refuse to start an hour of ingest when the thing that makes the result useful
  # is already known to be down. This is the only check that runs before any work,
  # because it is the only failure visible in advance and the only one whose cost
  # is measured in hours rather than seconds.
  def preflight!
    health = PythonAnnotationClient.health
    return if Array(health["usable"]).any?

    detail = Array(health["sources"]).reject { |s| s["available"] }
                                     .map { |s| "#{s['name']}: #{s['detail']}" }.join("; ")
    raise AnnotationUnavailable,
          "The annotation service has no usable catalogs, so this submission could " \
          "not be annotated or filtered. #{detail}"
  end

  # Catalog annotation, via the Python service.
  #
  # A hard failure RAISES and fails the job. A submission exists to produce
  # annotated, filtered variants; finishing with none of that under a green
  # "completed" status would misreport what the user actually received.
  #
  # Failing is safe here precisely because the ingest is not repeated: perform
  # re-uses an AnalysisRun whose _ingest receipt says complete, so a retry resumes
  # at annotation rather than re-loading millions of rows, and the run stays
  # available to `rake variants:annotate RUN=id`.
  #
  # A PARTIAL result — some sources up, some down — does NOT fail. That is a real
  # answer: evaluable filters are evaluated, and the rest report NOT EVALUATED by
  # name rather than silently passing everything. Returns a warning, or nil when
  # every source succeeded.
  def annotate!(job, run)
    job.update!(current_step: "Annotating variants", progress: 55)
    receipt = RemoteRunAnnotator.new(run, predictors: RemoteRunAnnotator::SUBMISSION_PREDICTORS,
                                          stop: -> { cancelled?(job) }).annotate!

    versions = run.tool_versions.deep_dup
    versions["_annotate"] = receipt
    run.update!(tool_versions: versions)

    logger.info("Variant ingest #{job.job_id}: annotated #{receipt['alleles_matched']}" \
                "/#{receipt['alleles_processed']} alleles, status=#{receipt['status']}")

    return nil if receipt["status"] == "complete"

    if receipt["alleles_matched"].to_i.zero?
      raise AnnotationUnavailable,
            "Annotation produced no results (#{receipt['unavailable_fields'].join(', ')} " \
            "unavailable), so no filter could be evaluated."
    end

    "Some annotation sources were unavailable (#{receipt['unavailable_fields'].join(', ')}); " \
      "filters using those fields report NOT EVALUATED."
  end

  # The PostgreSQL-backed annotation stages, all of them.
  #
  # This ran a hardcoded `%w[clinvar gene_evidence acmg]` — two short of
  # LocalRunAnnotation::DEFAULT_STAGES. The omissions were `clinvar_evidence` and,
  # far more consequentially, `cnv_score`: a copy-number submission through the web
  # was annotated by the structural source and then never scored, so the whole of
  # Phase 4's ClinGen scorer was reachable only from a rake task. Naming a subset
  # here also meant a stage added to DEFAULT_STAGES would silently not run for any
  # web submission.
  #
  # (The comment this replaces said the ACMG suggester was "deliberately not here"
  # because it reads the inheritance call. That was true of an earlier arrangement;
  # this method has one call site and it is *after* the cascade, so ACMG both was in
  # the list and belonged there.)
  #
  # A stage this host has not been configured for is not an incident. ClinVar and
  # the reference knowledge are optional bulk loads, and a lab that has not run
  # them should get the sources it does have without every submission returning
  # "analysis incomplete". Nor is a stage that does not apply to this run:
  # Exomiser and the phenotype match without HPO terms, relatedness for one
  # sample. Both come back `skipped` with their reason, are recorded in the run's
  # receipts where the results page shows them, and are deliberately not surfaced
  # as a job error. The log names each with its reason, since "not configured"
  # for a stage that merely did not apply sent people looking for a missing setup.
  #
  # A stage that raised something unexpected is a different matter and is
  # reported, because that is a fault rather than a configuration.
  def annotate_local!(job, run)
    outcomes = LocalRunAnnotation.new(run).run!

    skipped = outcomes.select { |o| o.status == "skipped" }
    logger.info("Variant ingest #{job.job_id}: #{skipped.size} stage(s) skipped, each with its reason — " \
                "#{skipped_summary(skipped)}") if skipped.any?

    failed = outcomes.select { |o| o.status == "failed" }
    return nil if failed.empty?

    failed.map { |o| "#{o.stage} annotation failed (#{o.reason})." }.join(" ").truncate(500)
  end

  def skipped_summary(skipped)
    skipped.map { |o| "#{o.stage} (#{o.reason.to_s.squish.truncate(200).presence || 'no reason given'})" }.join("; ")
  end

  # Inheritance labels + the filter cascade. Both are derived state over rows the
  # ingest already committed, and both are idempotent by construction
  # (the ingest writes the inheritance labels, or InheritanceDeriver rewrites them;
  # PassRunner resets prior pass state first),
  # so both are safely re-runnable from `rake variants:run_passes`.
  #
  # A failure here therefore does NOT fail the job. The ingest is the expensive,
  # durable artifact — millions of rows — and marking the job failed would invite a
  # resubmit that re-ingests all of them to recover a step that takes seconds. The
  # error is recorded on the job instead, so it stays visible rather than silent.
  # Returns the message to record, or nil on success.
  def derive_analysis!(job, run)
    stop_if_cancelled!(job)
    job.update!(current_step: "Deriving inheritance", progress: 70)
    tally = InheritanceDeriver.ensure!(run)
    logger.info("Variant ingest #{job.job_id}: inheritance #{tally.inspect}")
    stop_if_cancelled!(job)

    # After inheritance, because the strongest compound-het route reads the
    # maternal/paternal labels it just wrote.
    comp_het = CompoundHetDeriver.new(run).derive!
    logger.info("Variant ingest #{job.job_id}: compound het #{comp_het.inspect}")

    # Cascade first, evidence second. The cascade reads none of the evidence
    # stages' fields — filter_status, depth, genotype_quality, the two gnomAD
    # frequencies, typeseq, effect, distance_splice_junction, all of which the
    # catalog pass already wrote — so nothing is lost by ordering it first. What
    # is gained is that the evidence stages then know which alleles anyone will
    # ever read: on the reference trio, 20,863 rather than 5,279,525.
    stop_if_cancelled!(job)
    job.update!(current_step: "Running filter passes", progress: 80)
    # One payload table for every cascade's passes, built once (PassRunner).
    cascades = cascades_for(job, run).to_h { |template| [ template, FilterTemplates.fetch(template).upsert! ] }
    table = PassRunner.payload_table_for(run, cascades.values.flatten)
    begin
      cascades.each do |template, template_passes|
        passes = PassRunner.new(run).run!(template_passes, template: template, payload_table: table)
        summary = passes.map { |p| "#{p.ordinal}:#{p.variant_count || 'not-evaluated'}" }.join(" ")
        logger.info("Variant ingest #{job.job_id}: #{template} passes #{summary}")
      end
    ensure
      RunPayloads.drop_table(table)
    end
    record_cascades!(run, cascades.keys)

    # All three evidence stages, after the cascade. ClinVar and gene evidence used
    # to run before it; they are now scoped to candidates like ACMG, and running
    # them first would leave them nothing to scope to.
    stop_if_cancelled!(job)
    job.update!(current_step: "Adding ClinVar, gene and ACMG evidence", progress: 90)
    annotate_local!(job, run)   # returns a message for failed stages, nil otherwise
  rescue Cancelled
    raise
  rescue => e
    logger.error("Variant ingest #{job.job_id}: analysis failed after ingest: " \
                 "#{e.class}: #{e.message}")
    "Variants ingested, but downstream analysis failed (#{e.class}: #{e.message}). " \
      "Re-run it with `rake variants:run_passes RUN=#{run.id}`.".truncate(1000)
  end

  # Read fresh each time: the cancel arrives from a web request while this runs.
  def cancelled?(job) = Job.where(id: job.id, status: :cancelled).exists?

  def stop_if_cancelled!(job)
    raise Cancelled if cancelled?(job)
  end

  # Which cascades to run over this run.
  #
  # This was hardcoded to RareDiseaseCascade, which is why a copy-number
  # submission through the web was filtered by an SNV cascade that surfaces
  # nothing for it — `FilterTemplates::CnvCascade`, the nine-catalog
  # reciprocal-overlap matcher behind it and the ClinGen scorer were all reachable
  # only from a rake task.
  #
  # Content decides, not the file extension: a run holding any copy-number call
  # gets the CNV cascade, and a run holding anything else gets the SNV one. A
  # merged callset carrying both gets both, which is the case the cascade key on
  # analysis_passes exists for.
  #
  # A submitter-named template replaces the SNV choice rather than adding to it —
  # naming `newgs_snv` means "filter my sequence variants by the published
  # methods", not "and also by the default". It is validated against
  # FilterTemplates.names, because an unknown name has to be refused rather than
  # silently falling back to a cascade the submitter did not ask for.
  def cascades_for(job, run)
    @cascades_for ||= {}
    @cascades_for[run.id] ||= begin
      requested = job.respond_to?(:filter_template) ? job.filter_template.presence : nil
      if requested && !FilterTemplates.names.include?(requested)
        logger.warn("Variant ingest #{job.job_id}: unknown template #{requested.inspect}, " \
                    "using #{FilterTemplates::DEFAULT}")
        requested = nil
      end

      # A named CNV cascade goes in the CNV slot, not the SNV one. `newgs_cnv` and
      # `newgs_snv` are not alternatives — they filter different rows by different
      # published paragraphs — so naming the first must not silently drop the
      # sequence cascade.
      snv, cnv = FilterTemplates.cnv?(requested) ? [ nil, requested ] : [ requested, nil ]

      # The sequence cascade always runs: every run either holds sequence variants
      # or is empty, and on a pure-CNV file it returns a truthful zero rather than
      # leaving the results page with no passes at all.
      list = [ snv || FilterTemplates::DEFAULT ]
      # A CNV cascade the submitter asked for runs whether or not the structural
      # source found anything. `copy_number?` reads `cnv_kind`, which that source
      # writes — and a TCAG CNV report arrives already annotated and never goes
      # through it, so auto-detection alone would silently skip the one cascade the
      # submitter uploaded the file for.
      list << (cnv || FilterTemplates::CNV) if cnv || copy_number?(run)
      list
    end
  end

  # Does this run actually hold copy-number calls?
  #
  # Not `variant_class` — `DEL` covers a 3 bp deletion as readily as a 40 kb one,
  # and on the reference run 118 alleles were called DEL while only 39 carried a
  # `cnv_kind`. The dosage class is established by the structural source, not by
  # the ALT, so the right question is the one `ClingenCnvRunAnnotator` and
  # `CnvCascade` both already ask: did anything come back with `cnv_kind`?
  #
  # `jsonb_exists` rather than the `?` operator, for the reason EnrichmentScoped
  # documents: ActiveRecord consumes `?` as a bind placeholder before Postgres
  # sees it. No index serves the key test (a GIN index serves the operator, never
  # the function); the run's own index narrows it to the run's rows, and it stops
  # at the first match.
  #
  # A run annotated in reference mode has the structural source's fields in the
  # shared cache, not on its own rows (RunPayloads), so the base is asked as well.
  def copy_number?(run)
    return true if run.allele_annotations.where("jsonb_exists(payload, 'cnv_kind')").exists?

    snapshot = RunPayloads.base_snapshot(run)
    return false unless snapshot

    AlleleAnnotation.where(analysis_run_id: nil, source_key: RunPayloads::SOURCE, catalog_snapshot: snapshot)
                    .where(allele_id: run.run_variants.select(:allele_id))
                    .where("jsonb_exists(payload, 'cnv_kind')").exists?
  end

  # Which cascades ran, on the run's own receipt. Two cascades over one run means
  # a pass ordinal alone no longer identifies a pass, and a reader needs to know
  # whether the CNV cascade was among them without inferring it from the rows.
  def record_cascades!(run, templates)
    versions = run.tool_versions.deep_dup
    versions["_passes"] = { "templates" => templates, "ran_at" => Time.current.utc.iso8601 }
    run.update!(tool_versions: versions)
  end

  # Three separately-called per-sample VCFs, merged here rather than by the
  # submitter. Doing the merge ourselves is what makes joint_called=false a fact
  # instead of a self-report: a merge of separately-called files cannot produce a
  # jointly-called run, so a parent's absent genotype is silence, not hom-ref, and
  # every de novo it yields is correctly reported as unconfirmed.
  #
  # TrioMerger has each input normalized against the bioservice host's GRCh38
  # before merging, so that variants shared across files — possibly from different
  # callers or releases — share one canonical representation and actually line up.
  def merge_and_ingest_trio!(job, assembly_accession)
    inputs = job.source_files.map do |f|
      structural = Array(f["structural"]).map { |s| s["path"].to_s }
      mitochondrial = f.dig("mitochondrial", "path").presence
      [ f["path"].to_s, *structural, *mitochondrial ].each do |path|
        raise VariantTableIngester::Error, "trio input missing: #{path}" unless File.exist?(path)
      end
      { path: f["path"].to_s, role: f["role"], structural_paths: structural, mitochondrial_path: mitochondrial }.compact
    end
    job.update!(current_step: "Merging trio", progress: 20)

    opts = { inputs: inputs, work_dir: JobArtifacts.uploads_root.join(job.job_id, "merge").to_s,
             source_build: source_build(job) }
    opts[:assembly] = assembly_accession if assembly_accession.present?

    # merge! and the ingest are driven separately rather than through
    # merge_and_ingest!, purely so the step can be updated between them. Merging a
    # whole-autosome trio takes a couple of minutes and the ingest that follows
    # takes closer to an hour, so a single "Merging trio" label leaves the job
    # looking stuck for the longer of the two phases.
    merger = TrioMerger.new(**opts)
    result = merger.merge!
    job.update!(genome_file_path: result[:merged_path],
                current_step: "Ingesting variants", progress: 40)

    pedigree, sex_receipt = trio_pedigree(job, result)
    VcfTableIngester.new(
      job,
      assembly_accession: assembly_accession.presence || Grch38Contigs::ASSEMBLY_ACCESSION,
      sample_roles: result[:sample_roles],
      pedigree: pedigree,
      # Not read from the job: merging separately-called files can only produce a
      # non-joint-called run, whatever the submitter may have said. A trio of
      # gVCFs is still not joint-called, but its parents' reference blocks became
      # real 0/0 calls with depth and quality (the _normalize receipt's "gvcf").
      joint_called: false,
      # What the bioservice did, as the single-file path records it. Left out,
      # the run defaulted to "input_trusted" and its results page warned that the
      # files were never split or left-aligned.
      normalization_status: result[:status],
      tool_versions: result[:tool_versions].merge(sex_receipt)
    ).ingest!
  end

  # Each merged column's person as the form described them: the trio's sex and
  # affected status ride on source_files, keyed by role, and the merge says which
  # column each role became. A parent's sex is their role; the proband's comes
  # from the form or, failing that, from chrX.
  def trio_pedigree(job, result)
    by_role = job.source_files.to_h { |f| [ f["role"], f ] }
    pedigree = result[:sample_roles].to_h do |column, role|
      entry = by_role[role] || {}
      sex = entry["sex"].presence || PedigreeFile::ROLE_SEX[role]
      [ column, { sex: sex, affected: entry.key?("affected") ? entry["affected"] : :unstated } ]
    end
    declared = pedigree.transform_values { |attrs| attrs[:sex] }
    used, receipt = SampleSexResolver.resolve(declared: declared, check: result[:receipt]["sex_check"])
    pedigree.each do |column, attrs|
      attrs[:sex] = used[column]
      attrs.delete(:affected) if attrs[:affected] == :unstated
    end
    [ pedigree, receipt ]
  end

  def source_build(job)
    job.respond_to?(:source_build) && job.source_build.present? ? job.source_build : AssemblyGuard::GRCH38
  end

  # A single uploaded file. A VCF is normalized first — split, left-aligned and
  # REF-checked against GRCh38 — because every catalog is keyed on that
  # representation and an unnormalized indel misses all of them silently. See
  # VcfNormalizer for the measured cost of skipping it.
  #
  # An annotated table has no VCF representation to normalize; its ingester
  # records "n/a" and this leaves it alone.
  def ingest_single_file!(job, assembly_accession)
    return build_ingester(job, assembly_accession).ingest! unless job.job_type == "vcf_file"

    # Guard-then-normalize, in that order and from one place — see
    # VcfNormalizer.prepare! for why the order is not incidental. `rake
    # variants:ingest` calls the same method, so the CLI and the web upload cannot
    # drift into ingesting the same file differently.
    structural = Array(job.structural_files).map { |f| f["path"].to_s }
    structural.each do |path|
      raise VariantTableIngester::Error, "structural input missing: #{path}" unless File.exist?(path)
    end
    mitochondrial = job.try(:mitochondrial_file).to_h["path"].presence
    if mitochondrial && !File.exist?(mitochondrial)
      raise VariantTableIngester::Error, "chrM input missing: #{mitochondrial}"
    end
    result = VcfNormalizer.prepare!(
      source: job.genome_file_path,
      work_dir: JobArtifacts.uploads_root.join(job.job_id, "norm").to_s,
      source_build: source_build(job), structural_paths: structural, mitochondrial_path: mitochondrial
    )

    # The normalized copy is what gets ingested and what the run points at; the
    # submitter's upload is left untouched.
    job.update!(genome_file_path: result.path)
    pedigree = job.pedigree.to_h.to_h { |name, attrs| [ name, attrs.to_h.symbolize_keys ] }
    used, sex_receipt = SampleSexResolver.resolve(
      declared: pedigree.transform_values { |attrs| attrs[:sex] }, check: result.receipt["sex_check"]
    )
    used.each { |name, sex| (pedigree[name] ||= {})[:sex] = sex }
    build_ingester(job, assembly_accession,
                   normalization_status: result.status, pedigree: pedigree,
                   tool_versions: result.tool_versions.merge(sex_receipt)).ingest!
  end

  def build_ingester(job, assembly_accession, normalization_status: nil, tool_versions: {}, pedigree: nil)
    opts = { sample_roles: job.pedigree_roles }
    opts[:pedigree] = pedigree if pedigree.present?
    # nil means "not stated" and must stay :unset so the ingester keeps inferring;
    # only an explicit answer from the submitter should override that.
    opts[:joint_called] = job.joint_called unless job.joint_called.nil?
    opts[:assembly_accession] = assembly_accession if assembly_accession.present?
    opts[:normalization_status] = normalization_status if normalization_status
    opts[:tool_versions] = tool_versions if tool_versions.present?
    case job.job_type
    when "annotated_table" then AnnotatedTableIngester.new(job, **opts)
    when "vcf_file"        then VcfTableIngester.new(job, **opts)
    else
      raise VariantTableIngester::Error, "VariantIngestJob cannot handle job_type #{job.job_type}"
    end
  end
end
