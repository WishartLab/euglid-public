# CLI ingest of a VCF or annotated table into the canonical variant schema. The
# entry point for testing the pipeline against a real file (e.g. a GIAB VCF) without
# going through the web upload flow.
#
#   bundle exec rake variants:ingest FILE=../HG002_GRCh38_v5.0q_stvar.vcf.gz
#   bundle exec rake variants:ingest FILE=sample.tsv.gz              # auto-detects table
#   bundle exec rake variants:ingest FILE=big.vcf.gz LIMIT=50000     # cap rows for a quick run
#   bundle exec rake variants:ingest FILE=... KIND=vcf ASSEMBLY=GCF_000001405.40
#   bundle exec rake variants:ingest FILE=big.vcf.gz LIMIT=2000 NORMALIZE=0
#   bundle exec rake variants:ingest FILE=trio.vcf.gz \
#     ROLES=HG00405:proband,HG00403:father,HG00404:mother
#   bundle exec rake variants:ingest FILE=hg19.vcf.gz SOURCE_BUILD=GRCh37
#   bundle exec rake variants:ingest FILE=s.vcf.gz STRUCTURAL=s.cnv.vcf.gz,s.sv.vcf.gz
#   bundle exec rake variants:ingest FILE=s.vcf.gz MITO=s.mt.vcf.gz   # a separate chrM VCF
#
# LIMIT caps rows (smoke runs). KIND overrides auto-detection (vcf | table).
# NORMALIZE=0 skips the bcftools pass, which reads the whole file regardless of
# LIMIT — the run then reports `input_trusted`, which is what it is.
# ROLES declares the pedigree for a multi-sample VCF. Without it a file whose
# sample names carry no _C_/_M_/_F_ hint resolves to `cohort` with nil roles, and
# every per-sample predicate and all inheritance become unavailable — so the
# published cascade cannot be run from the CLI on real data at all.
namespace :variants do
  # The reclassification alert (docs/VARIANT_PIPELINE.md, "What other runs
  # know"): run after each weekly `clinvar:import`.
  desc "List runs' candidates whose ClinVar class changed since annotation (RUN=id|all, default all)"
  task clinvar_changes: :environment do
    runs = ENV["RUN"].present? && ENV["RUN"] != "all" ? AnalysisRun.where(id: ENV["RUN"]) : AnalysisRun.order(:id)
    abort "no analysis run found" if runs.none?

    runs.find_each do |run|
      result = ClinvarChanges.for(run)
      label = "run #{run.id} (#{run.job&.job_id})"
      case result["status"]
      when "compared"
        counts = result["counts"]
        side = Array(result["changes"]).select { |c| %w[new reclassified removed].include?(c["kind"]) }
        puts "#{label}: ClinVar #{result['annotated_release'] || 'unrecorded'} -> #{result['current_release']}: " \
             "#{counts.except('toward_pathogenic', 'toward_benign').map { |k, v| "#{v} #{k}" }.join(', ').presence || 'no changes'}" \
             "#{" (#{counts['toward_pathogenic']} toward pathogenic)" if counts['toward_pathogenic'].to_i.positive?}"
        side.first(20).each do |c|
          puts format("  %-12s %-9s %s:%d %s>%s  %s -> %s%s", c["kind"], c["gene"].to_s.first(9), c["chrom"], c["pos"],
                      c["ref"].to_s.first(10), c["alt"].to_s.first(10), c.dig("was", "classification") || "absent",
                      c.dig("now", "classification") || "absent", c["reviewed"] ? "  [reviewed]" : "")
        end
        puts "  ... #{side.size - 20} more" if side.size > 20
      when "same_release"
        puts "#{label}: annotated with the current ClinVar (#{result['current_release']})" if ENV["VERBOSE"] == "1"
      else
        puts "#{label}: #{result['reason']}" if ENV["VERBOSE"] == "1"
      end
    end
  end

  desc "Ingest a VCF or annotated table (FILE=path [KIND=vcf|table] [ASSEMBLY=acc] [LIMIT=n] [PED=family.ped] [SOURCE_BUILD=GRCh37] [STRUCTURAL=a.vcf.gz,b.vcf.gz] [MITO=s.mt.vcf.gz])"
  task ingest: :environment do
    file = ENV["FILE"] or abort "FILE=path is required"
    path = File.expand_path(file)
    abort "file not found: #{path}" unless File.exist?(path)

    kind = ENV["KIND"] || (path =~ /\.vcf(\.b?gz(ip)?)?\z/i ? "vcf" : "table")
    assembly = ENV["ASSEMBLY"].presence || Grch38Contigs::ASSEMBLY_ACCESSION
    limit = ENV["LIMIT"].presence&.to_i

    # ROLES=HG00405:proband,HG00403:father,HG00404:mother
    roles = ENV["ROLES"].to_s.split(",").filter_map do |pair|
      name, role = pair.split(":", 2).map { |v| v.to_s.strip }
      next if name.blank? || role.blank?
      unless Sample::PEDIGREE_ROLES.include?(role)
        abort "unknown pedigree role #{role.inspect} — known: #{Sample::PEDIGREE_ROLES.join(', ')}"
      end
      [ name, role ]
    end.to_h

    # PED=family.ped — family, sex and affected status for every sample, plus the
    # roles, derived from parentage rather than asserted twice (F12). ROLES= still
    # wins where both name the same sample.
    pedigree = if (ped = ENV["PED"].presence)
      begin
        file = PedigreeFile.load(File.expand_path(ped))
        puts "pedigree:       #{file.individuals.size} individuals from #{File.basename(ped)}"
        file.sample_attributes
      rescue PedigreeFile::Error => e
        abort "refused: #{e.message}"
      end
    end

    AnnotationProfiles::TcagAnnovar.upsert! if kind == "table"

    job = Job.create!(
      job_type: (kind == "vcf" ? :vcf_file : :annotated_table),
      status: :running, started_at: Time.current,
      genome_filename: File.basename(path), genome_file_path: path
    )

    ingester_class = (kind == "vcf" ? VcfTableIngester : AnnotatedTableIngester)
    started = Time.current
    begin
      opts = { assembly_accession: assembly, max_records: limit }
      # A multi-sample VCF whose sample names carry no _C_/_M_/_F_ hint resolves to
      # `cohort` with every role nil, and then every `sample: "proband"` predicate
      # is unavailable and no inheritance derives — so the published cascade cannot
      # be exercised from the CLI at all. The web path has taken submitter-declared
      # roles since Phase 0; this is the same hash, which is why it is a mapping
      # rather than a positional list.
      opts[:sample_roles] = roles if roles.any?
      opts[:pedigree] = pedigree if pedigree.present?
      # The same guard-then-normalize the web upload gets. Until 2026-09-04 this
      # task ingested straight from the submitted file, so a CLI run — the way
      # every step of this pipeline is verified by hand — was the one path that
      # skipped normalization and reported `input_trusted`.
      #
      # NORMALIZE=0 opts out. bcftools reads the whole file, so a LIMIT=2000 smoke
      # run over a whole-genome VCF pays for the entire genome to ingest two
      # thousand rows; the skip keeps that usable and the run still says
      # `input_trusted`, which is true.
      if kind == "vcf" && ENV["NORMALIZE"] != "0"
        # The job's directory, made before the bioservice is asked to write into
        # it, so the path resolves to the shared data directory a pipeline host
        # mounts (BioServiceClient.portable_path).
        FileUtils.mkdir_p(Rails.root.join("data", "uploads", job.job_id))
        # SOURCE_BUILD=GRCh37 asks for the liftover, as ticking it on the form
        # does; STRUCTURAL= adds the same person's copy-number/SV VCFs, and
        # MITO= a separate chrM VCF of the same samples.
        structural = ENV["STRUCTURAL"].to_s.split(",").map { |f| File.expand_path(f.strip) }.reject(&:empty?)
        structural.each { |f| abort "file not found: #{f}" unless File.exist?(f) }
        mitochondrial = ENV["MITO"].presence&.then { |f| File.expand_path(f.strip) }
        abort "file not found: #{mitochondrial}" if mitochondrial && !File.exist?(mitochondrial)
        result = VcfNormalizer.prepare!(
          source: path,
          work_dir: Rails.root.join("data", "uploads", job.job_id, "norm").to_s,
          source_build: ENV["SOURCE_BUILD"].presence || AssemblyGuard::GRCH38,
          structural_paths: structural, mitochondrial_path: mitochondrial
        )
        job.update!(genome_file_path: result.path)
        opts[:normalization_status] = result.status
        opts[:tool_versions] = result.tool_versions
        puts "normalized:     #{result.receipt['command']}"
        puts "lifted:         #{result.liftover['inputs'].map { |k, v| "#{k} #{v['lifted']}/#{v['records']}" }.join(', ')}" if result.liftover
      end
      run = ingester_class.new(job, **opts).ingest!
    rescue AssemblyGuard::WrongAssembly, VcfNormalizer::Refused, VcfNormalizer::Error => e
      # The job row is created before the ingest, so a refusal has to close it out
      # or the CLI leaves a run-forever job behind. Aborting rather than raising
      # keeps a submitter-facing message from arriving as a backtrace: nothing here
      # is a bug to report — the file is the wrong build, or the bioservice refused
      # it (a REF mismatch, or no GRCh38 reference on its host).
      job.update!(status: :failed, completed_at: Time.current, error_message: e.message)
      abort "refused: #{e.message}"
    end
    job.update!(status: :completed, progress: 100, completed_at: Time.current)
    elapsed = (Time.current - started).round(1)

    puts "── variant ingest complete ──────────────────────────────"
    puts "job:            #{job.job_id}"
    puts "analysis_run:   #{run.id}"
    puts "provider:       #{run.annotation_provider}"
    puts "study_design:   #{run.study_design}"
    puts "samples:        #{run.samples.order(:ordinal).pluck(:name, :pedigree_role).inspect}"
    if run.samples.count > 1 && run.samples.where.not(pedigree_role: nil).none?
      puts "  (no pedigree roles — pass ROLES=name:proband,... to make this a trio;"
      puts "   without them every per-sample predicate and all inheritance report unavailable)"
    end
    puts "available:      #{run.available_fields.sort.inspect}"
    # Proved-versus-assumed, on the line where someone is already looking. A run
    # that merely declared its build should not read the same as one whose header
    # established it.
    if (asm = run.tool_versions["_assembly"])
      puts "assembly:       #{asm['detected'] || 'not stated in header'} " \
           "(#{asm['evidence'] || 'accepted as declared'})"
    end
    puts "records in:     #{run.records_in}"
    puts "records loaded: #{run.records_loaded}"
    puts "records reject: #{run.records_rejected}"
    puts "alleles:        #{run.alleles.count}"
    puts "variant_calls:  #{run.variant_calls.count}"
    puts "elapsed:        #{elapsed}s"
    puts "─────────────────────────────────────────────────────────"
  end

  # Merge three separately-called per-sample VCFs into one multi-sample trio, ingest it
  # as a NON-joint-called run (roles explicit), and derive inheritance. This is the
  # end-to-end trio validation against real GIAB data.
  #
  #   bundle exec rake variants:merge_trio REGION=chr1:1-5000000
  #   bundle exec rake variants:merge_trio                       # whole chr1-22 (slow)
  #   bundle exec rake variants:merge_trio PROBAND=.. MOTHER=.. FATHER=.. REFERENCE=..
  #
  # Defaults point at the GIAB HG002/HG003/HG004 v4.2.1 benchmark files at the repo root.
  # REGION restricts for speed. `bcftools norm -f` checks REF against the bioservice
  # host's REFERENCE_FASTA_PATH; REFERENCE=/path names another FASTA, and
  # REFERENCE=none skips the check for inputs that are already normalized (GIAB).
  desc "Annotate an already-ingested run via the Python service (RUN=id|latest [SOURCES=a,b] [PREDICTORS=rare])"
  task annotate: :environment do
    run = if ENV["RUN"].to_s == "latest" || ENV["RUN"].blank?
            AnalysisRun.order(id: :desc).first
    else
            AnalysisRun.find(ENV["RUN"])
    end
    abort "no analysis run found" unless run

    # Checked up front rather than discovered batch by batch: a run of millions of
    # alleles should not spend an hour finding out a catalog was never mounted.
    health = PythonAnnotationClient.health
    puts "── annotation service ────────────────────────────────────"
    Array(health["sources"]).each do |s|
      puts format("  %-6s %-16s %s", s["available"] ? "ok" : "MISS", s["name"], s["detail"])
    end
    abort "no annotation source is usable on the service host" if Array(health["usable"]).empty?

    sources = ENV["SOURCES"].presence&.split(",")&.map(&:strip)
    started = Time.current
    # Every allele scored unless asked otherwise: the benchmark assesses every
    # curated variant, common ones included. PREDICTORS=rare is what an upload does.
    receipt = RemoteRunAnnotator.new(run, sources: sources, predictors: ENV["PREDICTORS"]).annotate!

    versions = run.tool_versions.deep_dup
    versions["_annotate"] = receipt
    run.update!(tool_versions: versions)

    puts "── annotated run ##{run.id} in #{(Time.current - started).round(1)}s ──"
    puts "  alleles: #{receipt['alleles_matched']} matched of #{receipt['alleles_processed']}"
    receipt["sources"].each do |name, o|
      puts format("  %-16s %-10s %s", name, o["status"],
                  o["status"] == "ok" ? "#{o['matched']}/#{o['processed']}" : o["reason"])
    end
    if receipt["unavailable_fields"].any?
      puts "  unavailable fields: #{receipt['unavailable_fields'].join(', ')}"
    end
  end

  desc "Annotate an already-ingested run against the ClinVar table (RUN=id|latest)"
  task annotate_clinvar: :environment do
    run = if ENV["RUN"].to_s == "latest" || ENV["RUN"].blank?
            AnalysisRun.order(id: :desc).first
    else
            AnalysisRun.find(ENV["RUN"])
    end
    abort "no analysis run found" unless run

    # Delegated so this writes the same receipt key as the ingest job's own run
    # (`_clinvar`). Two names for one stage means the results page counts the
    # sources of a rake-annotated run differently from a job-annotated one.
    outcome = LocalRunAnnotation.new(run, stages: %w[clinvar]).run!.first
    abort "clinvar #{outcome.status}: #{outcome.reason}" unless outcome.ok?
    receipt = outcome.receipt

    puts "── clinvar for run ##{run.id} in #{receipt['seconds']}s ──"
    puts "  alleles: #{receipt['alleles_matched']} matched of #{receipt['alleles_processed']}"
    puts "  table:   #{receipt['records']} rows (#{receipt['storage']})"
    puts "  fields:  #{receipt['fields'].size} declared on the run"
    if receipt["alleles_matched"].zero?
      puts "  WARNING: zero matches. A contig-naming mismatch looks exactly like this."
    end
  end

  # The PostgreSQL-backed stages, in dependency order, in one command.
  #
  # ClinVar and gene evidence can run as soon as the catalog annotation has, but
  # ACMG cannot: PS2 and PM6 read the inheritance label, so a trio must have been
  # derived first. Running `STAGES=acmg` before `variants:run_passes` on a trio
  # silently loses the de novo evidence rather than erroring.
  desc "Run the PostgreSQL-backed annotation stages " \
       "(RUN=id|latest [STAGES=clinvar,clinvar_evidence,gene_evidence,acmg])"
  task annotate_local: :environment do
    run = if ENV["RUN"].to_s == "latest" || ENV["RUN"].blank?
            AnalysisRun.order(id: :desc).first
    else
            AnalysisRun.find(ENV["RUN"])
    end
    abort "no analysis run found" unless run

    stages = ENV["STAGES"].presence&.split(",")&.map(&:strip) || LocalRunAnnotation::DEFAULT_STAGES
    started = Time.current
    outcomes = LocalRunAnnotation.new(run, stages: stages).run!

    puts "── local annotation for run ##{run.id} in #{(Time.current - started).round(1)}s ──"
    outcomes.each do |outcome|
      if outcome.ok?
        r = outcome.receipt
        puts format("  %-14s %-9s %s matched of %s in %ss",
                    outcome.stage, r["status"], r["alleles_matched"], r["alleles_processed"], r["seconds"])
      else
        puts format("  %-14s %-9s %s", outcome.stage, outcome.status, outcome.reason)
      end
    end

    acmg = outcomes.find { |o| o.stage == "acmg" && o.ok? }&.receipt
    cnv  = outcomes.find { |o| o.stage == "cnv_score" && o.ok? }&.receipt

    if acmg && acmg["classifications"].present?
      puts "── ACMG suggestions ──"
      acmg["classifications"].sort_by { |_, count| -count }.each do |name, count|
        puts format("  %-24s %7d", name, count)
      end
      puts "  criteria: " + acmg["criteria"].map { |code, count| "#{code}×#{count}" }.join("  ") \
        if acmg["criteria"].present?
    end

    # Silence here used to be indistinguishable from "the suggester found nothing",
    # which is a different claim from "the suggester does not apply".
    unmappable = acmg&.dig("pm2_withheld_unmappable").to_i
    if unmappable.positive?
      puts format("  PM2 withheld on %d allele%s in unmappable regions — segmental " \
                  "duplications and tandem repeats, where gnomAD cannot establish absence",
                  unmappable, ("s" unless unmappable == 1))
    end

    declined = acmg&.dig("declined_copy_number").to_i
    if declined.positive?
      puts format("  %d copy-number call%s declined by ACMG/AMP — scored under ClinGen instead",
                  declined, ("s" unless declined == 1))
    end
    intragenic = acmg&.dig("intragenic_copy_number").to_i
    if intragenic.positive?
      puts format("  %d copy-number call%s inside one gene assessed under ACMG/AMP, as ClinGen 2E directs",
                  intragenic, ("s" unless intragenic == 1))
    end

    if cnv && cnv["classifications"].present?
      puts "── ClinGen CNV scores ──"
      cnv["classifications"].sort_by { |_, count| -count }.each do |name, count|
        puts format("  %-24s %7d", name, count)
      end
      puts "  sections: " + cnv["sections"].map { |code, count| "#{code}×#{count}" }.join("  ") \
        if cnv["sections"].present?
    end
  end

  # What a researcher actually wants to read: the alleles the suggester found
  # evidence for, most evidence first. This is the shortlist the filter cascade
  # narrows to and the ACMG stage ranks.
  desc "Show the candidate variants an annotated run turned up (RUN=id|latest [LIMIT=n] [TIER=pathogenic,...])"
  task candidates: :environment do
    run = if ENV["RUN"].to_s == "latest" || ENV["RUN"].blank?
            AnalysisRun.order(id: :desc).first
    else
            AnalysisRun.find(ENV["RUN"])
    end
    abort "no analysis run found" unless run

    tiers = ENV["TIER"].presence&.split(",")&.map(&:strip) ||
            %w[pathogenic likely_pathogenic uncertain_significance]
    limit = Integer(ENV.fetch("LIMIT", 40))

    rows = AlleleAnnotation
      .select("allele_annotations.payload, a.chrom_label, a.pos, a.ref, a.alt, rv.inheritance")
      .joins(ActiveRecord::Base.sanitize_sql_array([
        "JOIN alleles a ON a.id = allele_annotations.allele_id " \
        "JOIN run_variants rv ON rv.allele_id = a.id AND rv.analysis_run_id = ?", run.id
      ]))
      .where(analysis_run_id: run.id, source_key: AlleleAnnotation::NATIVE_SOURCE)
      .where("COALESCE(allele_annotations.payload->>'acmg_classification', " \
             "allele_annotations.payload->>'cnv_classification') IN (?)", tiers)
      .order(Arel.sql(
        "jsonb_array_length(coalesce(allele_annotations.payload->'acmg_criteria', '[]'::jsonb)) DESC, " \
        "(allele_annotations.payload->>'cnv_score')::numeric DESC NULLS LAST, a.pos"
      ))
      .limit(limit)
      .to_a

    if rows.empty?
      # Two different empty states, and telling them apart is the point. A run of
      # copy-number calls carries no ACMG classification *by design* — the
      # suggester declines them and ClingenCnvScore scores them instead — so the
      # old message told you to run the stage you had just run.
      scored = AlleleAnnotation
        .where(analysis_run_id: run.id, source_key: AlleleAnnotation::NATIVE_SOURCE)
        .where("allele_annotations.payload->>'acmg_classification' IS NOT NULL " \
               "OR allele_annotations.payload->>'cnv_classification' IS NOT NULL")
        .group(Arel.sql("COALESCE(allele_annotations.payload->>'acmg_classification', " \
                        "allele_annotations.payload->>'cnv_classification')"))
        .count

      if scored.empty?
        puts "nothing in run ##{run.id} carries a classification " \
             "(run `rake variants:annotate_local RUN=#{run.id}` first)"
      else
        puts format("no candidate in run #%d falls in %s", run.id, tiers.join(", "))
        puts "  classified instead: " +
             scored.sort_by { |_, count| -count }.map { |name, count| "#{name}×#{count}" }.join("  ")
      end
      next
    end

    puts format("── %d candidate%s in run #%d ──", rows.size, ("s" unless rows.size == 1), run.id)
    rows.each do |row|
      p = row.payload
      cnv = p["acmg_classification"].blank? && p["cnv_classification"].present?

      # Without the change itself, three deletions sharing a start position print
      # as three identical lines. chr11:1255550 had exactly that: 236 bp, 118 bp
      # and a third call, indistinguishable on screen.
      change = if cnv
                 "#{p['cnv_kind']} #{p['cnv_length']}bp"
      else
                 "#{row.ref.to_s.truncate(8)}>#{row.alt.to_s.truncate(8)}"
      end
      puts format("%-6s %-11s %-18s %-22s %s",
                  row.chrom_label, row.pos, change,
                  ((cnv && p["cnv_gene_symbols"].presence) || p["gene_symbol"] ||
                   p["dbnsfp_gene_symbol"] || "?").to_s.truncate(22),
                  cnv ? "#{p['cnv_classification']}  (ClinGen CNV #{p['cnv_score']})"
                      : p["acmg_classification"])

      if cnv
        # Sections, not criteria. Printing an empty ACMG criteria line under a CNV
        # reads as "assessed, no evidence found" when the truth is "assessed under
        # a different framework", which is the opposite of honest.
        puts format("       [%s]", row.inheritance) if row.inheritance
        (p["cnv_score_sections"] || {}).each do |code, detail|
          puts format("       %-6s %+.2f  %s", code, detail["points"].to_f, detail["why"])
        end
        (p["cnv_score_not_evaluated"] || {}).each do |code, why|
          puts format("       %-6s   n/e  %s", code, why)
        end
      else
        puts format("       %s%s",
                    Array(p["acmg_criteria"]).join(" "),
                    row.inheritance ? "  [#{row.inheritance}]" : "")
        Array(p["acmg_criteria"]).each do |code|
          why = p.dig("acmg_evidence", code, "why")
          puts format("       %-6s %s", code, why) if why
        end
      end
      puts
    end
  end

  desc "Backfill vaf and info.* onto a run ingested before they existed (RUN=id|latest)"
  task backfill_fields: :environment do
    run =
      if ENV["RUN"].to_s == "latest" || ENV["RUN"].blank?
        AnalysisRun.order(id: :desc).first
      else
        AnalysisRun.find(ENV["RUN"])
      end
    abort "no analysis run found" unless run

    before = run.available_fields.size
    started = Time.current
    result = RunFieldBackfill.new(run).run!

    puts "── backfilled run ##{run.id} in #{(Time.current - started).round(1)}s ──"
    puts "  vaf written to #{result.vaf_filled} call(s)"
    if result.vaf_skipped_multiallelic.positive?
      puts "  #{result.vaf_skipped_multiallelic} multi-allelic call(s) left null — the summed"
      puts "  allele depth a fresh ingest divides by is not recoverable from the table, and"
      puts "  dividing by ref+alt alone would overstate the ratio"
    end
    puts "  available_fields #{before} -> #{run.reload.available_fields.size}"
    added = run.available_fields.grep(/\Ainfo\./)
    puts "  info.* now filterable: #{added.size}" if added.any?
  end

  # A run lifted from GRCh37 before 7 December 2026 kept no GRCh37 positions, so
  # the read view cannot open its reads. This lifts the job's own file again and
  # copies SRC_CHROM/SRC_POS onto the run's rows (SourcePositionBackfill). Counts
  # only are printed.
  desc "Give runs lifted from GRCh37 the GRCh37 positions the read view needs " \
       "(RUN=id[,id...]; SCOPE=candidates|all; SOURCE=path for one run; FORCE=1; KEEP=1; PARALLEL=4 at a time)"
  task backfill_source_positions: :environment do
    ids = ENV["RUN"].to_s.split(",").map(&:strip).reject(&:empty?)
    abort "RUN=<id>[,<id>...] is required" if ids.empty?
    abort "SOURCE names one run's file: give one RUN with it" if ENV["SOURCE"].present? && ids.size > 1

    runs = ids.map { |id| AnalysisRun.find(id) }
    options = { scope: ENV.fetch("SCOPE", "candidates"), source: ENV["SOURCE"],
                force: ENV["FORCE"] == "1", keep: ENV["KEEP"] == "1" }
    workers = Integer(ENV.fetch("PARALLEL", "4")).clamp(1, 8)
    DatabasePool.ensure_at_least!(workers * 2 + 1)
    queue = Queue.new
    runs.each { |run| queue << run }
    queue.close
    failures = Queue.new
    output = Mutex.new
    Array.new([ workers, runs.size ].min) do
      Thread.new do
        while (run = queue.pop)
          Rails.application.executor.wrap do
            result = SourcePositionBackfill.new(run, **options).run!
            line = if result.skipped
              "run #{run.id}: skipped, #{result.skipped}"
            else
              "run #{run.id}: #{result.rows_filled} of #{result.rows_in_scope} #{result.scope} rows " \
                "now carry their GRCh37 position (#{result.records_with_position} records lifted) " \
                "in #{result.seconds}s"
            end
            output.synchronize { puts line }
          rescue SourcePositionBackfill::Error, VcfNormalizer::Error, BioServiceClient::Error => e
            output.synchronize { warn "run #{run.id}: #{e.message}" }
            failures << run.id
          end
        end
      end
    end.each(&:join)
    abort "#{failures.size} failed" unless failures.empty?
  end

  # Re-record the seam fixture from the live service.
  #
  # Needed when a catalog is upgraded and its answers legitimately change, or when
  # the request gains loci. Writes both copies together — spec/fixtures and
  # bioservice/tests/fixtures must stay byte-identical or the two suites assert
  # against different exchanges and neither notices.
  #
  # Review the diff before committing. A field that changed value is a real change
  # in what the pipeline reports, and the point of the fixture is that such a
  # change is visible rather than silent.
  desc "Re-record spec/fixtures/annotation_seam from the live annotation service"
  task refresh_seam_fixture: :environment do
    rails_dir = Rails.root.join("spec/fixtures/annotation_seam")
    python_dir = Rails.root.join("bioservice/tests/fixtures")
    request = JSON.parse(rails_dir.join("annotate_request.json").read)

    loci = request["loci"].map(&:symbolize_keys)
    puts "posting #{loci.size} loci to the annotation service..."
    response = PythonAnnotationClient.annotate(loci: loci, assembly: request["assembly"])

    unusable = response["sources"].reject { |_, s| s["status"] == "ok" }
    if unusable.any?
      abort "refusing to record a fixture with unusable sources: " \
            "#{unusable.map { |n, s| "#{n} (#{s['reason']})" }.join(', ')}"
    end

    body = JSON.pretty_generate(response) + "\n"
    [ rails_dir, python_dir ].each { |dir| dir.join("annotate_response.json").write(body) }

    # The request travels with the response. Adding a locus means hand-editing the
    # request, and only the Rails copy is the one anyone edits — leaving the Python
    # copy behind makes the two suites assert against different exchanges, which is
    # precisely what the seam contract test refuses to allow.
    python_dir.join("annotate_request.json").write(rails_dir.join("annotate_request.json").read)

    puts "recorded #{response['results'].size} results from " \
         "#{response['sources'].size} sources into both trees"
    puts "  #{rails_dir.join('annotate_response.json')}"
    puts "  #{python_dir.join('annotate_response.json')}"
    puts "review the diff before committing — a changed value is a changed answer"
  end

  # The other half of the end-to-end test.
  #
  # spec/integration/variant_pipeline_e2e_spec.rb runs the same chain in CI with the
  # service replayed from a recorded fixture — fast, hermetic, and blind to whether
  # the catalogs on this host are still where they were. This runs it for real:
  # live service, real gnomAD, real ANNOVAR, real dbNSFP, and compares the answers
  # against what the fixture recorded.
  #
  # A disagreement means the catalogs moved, a release changed its values, or the
  # service regressed — none of which the CI spec can see, and all of which have
  # happened. ANNOVAR_ROOT was silently corrupted once by an appended env var and
  # the consequence source reported unavailable for a day.
  desc "Verify the live annotation service still returns what the CI fixture recorded"
  task verify_seam: :environment do
    fixture_dir = Rails.root.join("spec/fixtures/annotation_seam")
    request  = JSON.parse(fixture_dir.join("annotate_request.json").read)
    expected = JSON.parse(fixture_dir.join("annotate_response.json").read)

    puts "── live annotation service ───────────────────────────────"
    health = PythonAnnotationClient.health
    Array(health["sources"]).each do |s|
      puts format("  %-6s %-16s %s", s["available"] ? "ok" : "MISS", s["name"], s["detail"])
    end

    loci = request["loci"].map(&:symbolize_keys)
    actual = PythonAnnotationClient.annotate(loci: loci, assembly: request["assembly"])

    expected_ann = expected["results"].to_h { |r| [ r["key"], r["annotations"] ] }
    actual_ann   = actual["results"].to_h { |r| [ r["key"], r["annotations"] ] }

    # Compared field by field rather than as whole objects: a source added since the
    # fixture was recorded is new information, not a regression. A field that
    # changed value, or vanished, is.
    changed = []
    missing = []
    expected_ann.each do |key, fields|
      got = actual_ann[key] || {}
      fields.each do |field, want|
        if !got.key?(field)
          missing << "key #{key} #{field}: gone (was #{want.inspect})"
        elsif got[field] != want
          changed << "key #{key} #{field}: #{want.inspect} -> #{got[field].inspect}"
        end
      end
    end
    added = actual_ann.sum { |k, f| (f.keys - expected_ann.fetch(k, {}).keys).size }

    puts "── against spec/fixtures/annotation_seam ─────────────────"
    puts "  loci:          #{loci.size}"
    puts "  fields agreed: #{expected_ann.sum { |_, f| f.size } - changed.size - missing.size}"
    puts "  fields added:  #{added}" if added.positive?

    (missing + changed).first(25).each { |line| puts "  DIFF #{line}" }

    if missing.empty? && changed.empty?
      puts "  the live service agrees with the fixture"
    else
      abort "  #{missing.size} missing, #{changed.size} changed — " \
            "regenerate the fixture if this change is intended"
    end
  end

  desc "Merge + ingest a per-sample trio and derive inheritance (REGION=chr1:1-5000000)"
  task merge_trio: :environment do
    root = Rails.root.join("..")
    proband = File.expand_path(ENV["PROBAND"] || root.join("HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz").to_s)
    mother  = File.expand_path(ENV["MOTHER"]  || root.join("HG004_GRCh38_1_22_v4.2.1_benchmark.vcf.gz").to_s)
    father  = File.expand_path(ENV["FATHER"]  || root.join("HG003_GRCh38_1_22_v4.2.1_benchmark.vcf.gz").to_s)
    [ [ "PROBAND", proband ], [ "MOTHER", mother ], [ "FATHER", father ] ].each do |label, p|
      abort "#{label} file not found: #{p}" unless File.exist?(p)
    end

    region = ENV["REGION"].presence
    limit  = ENV["LIMIT"].presence&.to_i
    ref_env = ENV["REFERENCE"].presence
    reference =
      if ref_env == "none" then :none
      elsif ref_env then File.expand_path(ref_env)
      else :configured
      end

    job = Job.create!(
      job_type: :vcf_file, status: :running, started_at: Time.current,
      genome_filename: "trio_merge #{[ File.basename(proband), File.basename(father), File.basename(mother) ].join(' + ')}"
    )
    work = Rails.root.join("data/uploads", job.job_id).to_s

    puts "── trio merge ────────────────────────────────────────────"
    puts "proband: #{proband}"
    puts "mother:  #{mother}"
    puts "father:  #{father}"
    puts "region:  #{region || '(whole file)'}"
    reference_label = case reference
    when :none then "(none — split only)"
    when :configured then "(the bioservice's REFERENCE_FASTA_PATH)"
    else reference
    end
    puts "norm -f: #{reference_label}"
    puts "work:    #{work}"
    puts "merging + normalizing (the bioservice runs bcftools)…"

    merger = TrioMerger.new(
      inputs: [
        { path: proband, role: Sample::PROBAND },
        { path: mother,  role: Sample::MOTHER },
        { path: father,  role: Sample::FATHER }
      ],
      reference: reference, work_dir: work, region: region,
      # SOURCE_BUILD=GRCh37 lifts the three files to GRCh38 first.
      source_build: ENV["SOURCE_BUILD"].presence || AssemblyGuard::GRCH38
    )

    started = Time.current
    begin
      run = merger.merge_and_ingest!(job, max_records: limit)
    rescue AssemblyGuard::WrongAssembly, VcfNormalizer::Refused => e
      # The same close-out as variants:ingest: the job row already exists, so a
      # refusal that only raised would leave it running forever.
      job.update!(status: :failed, completed_at: Time.current, error_message: e.message)
      abort "refused: #{e.message}"
    end
    ingest_elapsed = (Time.current - started).round(1)

    started = Time.current
    tally = InheritanceDeriver.ensure!(run)
    derive_elapsed = (Time.current - started).round(1)

    job.update!(status: :completed, progress: 100, completed_at: Time.current)

    puts "── ingest ────────────────────────────────────────────────"
    puts "job:            #{job.job_id}"
    puts "analysis_run:   #{run.id}"
    puts "study_design:   #{run.study_design}"
    puts "joint_called:   #{run.joint_called.inspect}"
    puts "samples:        #{run.samples.order(:ordinal).pluck(:name, :pedigree_role).inspect}"
    puts "records loaded: #{run.records_loaded}"
    puts "alleles:        #{run.alleles.count}"
    puts "variant_calls:  #{run.variant_calls.count}"
    puts "ingest elapsed: #{ingest_elapsed}s"
    puts "── inheritance (proband findings) ────────────────────────"
    total = tally.values.sum
    if total.zero?
      puts "(none — no proband-carried variants?)"
    else
      tally.sort_by { |_, c| -c }.each do |label, count|
        puts format("  %-22s %8d  (%5.1f%%)", label, count, 100.0 * count / total)
      end
      puts "  #{'-' * 40}"
      puts format("  %-22s %8d", "total labelled", total)
    end
    puts "derive elapsed: #{derive_elapsed}s"
    puts "─────────────────────────────────────────────────────────"
    puts "note: GIAB benchmark VCFs assert only variant sites (no 0/0), so parents are"
    puts "      never a confident hom-ref — de novo correctly degrades to _unconfirmed,"
    puts "      and parent-of-origin to 'inherited', rather than being over-claimed."
  end
end
