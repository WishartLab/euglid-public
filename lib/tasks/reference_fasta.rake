# Reference-FASTA migration tasks.
#
# Moves chromosome nucleotide sequence out of Postgres (chromosomes.sequence,
# ~266 GB compressed in production) into bgzip'd, faidx-indexed whole-genome
# FASTA files on disk — one per genome, all contigs in one file, named by their
# RefSeq accession. This shrinks the database and its backups dramatically, gives
# true random access (faidx seek vs. decompressing a TOASTed value from the
# start), and produces the FASTA that bcftools/samtools/snpEff need on disk.
#
# The FASTA is written next to the genome's other artifacts (cgview.json.gz,
# similarity.tsv, genome.sig) under data/genomes/<taxon>/<accession>/, so
# rake data:relocate_paths / genomes:rebase_paths keep working.
#
# ── Run order ────────────────────────────────────────────────────────────────
#   1. rails db:migrate                         # adds genomes.reference_fasta_* columns
#   2. rake reference_fasta:export              # export + verify + record path (resumable)
#   3. rake reference_fasta:status              # watch progress across all genomes
#   4. deploy the repointed sequence reader     # Api::VariantsController#sequence
#   5. rake reference_fasta:verify              # final gate before dropping anything
#   6. rails db:migrate (drop-column migration) # reclaim the space — deliberate, guarded
#
# Nothing here is destructive: the in-DB sequence is untouched. Purging it is a
# separate, guarded step (20260721140000_drop_chromosomes_sequence_column).
#
# ── Requirements ─────────────────────────────────────────────────────────────
# `bgzip` and `samtools` must be callable. They ship with the bioservice conda
# env; if that env isn't on the Rails user's PATH, point at them explicitly:
#   SAMTOOLS_BIN=/opt/conda/envs/euglid/bin/samtools \
#   BGZIP_BIN=/opt/conda/envs/euglid/bin/bgzip \
#   rake reference_fasta:export
#
# ── Options (ENV) ────────────────────────────────────────────────────────────
#   ACCESSION=GCF_000146045.2   only this genome (great for a first test run)
#   LIMIT=10                    process at most N genomes this run
#   FORCE=1                     re-export even if a verified FASTA already exists
#   WRAP=60                     FASTA line width (default 60; must be consistent)

require "open3"
require "digest"

namespace :reference_fasta do
  # ── helpers ────────────────────────────────────────────────────────────────

  def rf_genomes_root
    dir = ENV["GENOMES_DIR"].presence
    dir ? Pathname.new(dir) : Rails.root.join("data", "genomes")
  end

  def rf_bgzip_bin    = ENV["BGZIP_BIN"].presence    || "bgzip"
  def rf_samtools_bin = ENV["SAMTOOLS_BIN"].presence || "samtools"
  def rf_wrap_width   = (ENV["WRAP"].presence || 60).to_i

  # Fail early with a clear message if the tools aren't reachable, rather than
  # part-way through a multi-hour run.
  def rf_check_tools!
    [ rf_bgzip_bin, rf_samtools_bin ].each do |bin|
      ok = system("which", bin, out: File::NULL, err: File::NULL) ||
           (File.executable?(bin) rescue false)
      next if ok

      abort <<~MSG
        Could not find `#{bin}` on PATH.
        Point at the bioservice conda env, e.g.:
          SAMTOOLS_BIN=/opt/conda/envs/euglid/bin/samtools \\
          BGZIP_BIN=/opt/conda/envs/euglid/bin/bgzip \\
          rake reference_fasta:#{ENV['RF_TASK'] || 'export'}
      MSG
    end
  end

  # The genome's on-disk directory. Derived from an existing artifact path so the
  # FASTA lands beside cgview.json.gz in the correct taxon subdir — the same
  # place data:relocate_paths already manages. Falls back to a flat
  # <genomes_root>/<accession> only when the genome has no recorded artifacts.
  def rf_genome_dir(genome)
    anchor = genome.cgview_json_path.presence ||
             genome.similarity_tsv_path.presence ||
             genome.sourmash_signature_path.presence
    return Pathname.new(File.dirname(anchor)) if anchor

    rf_genomes_root.join(genome.accession_number)
  end

  def rf_run(*args)
    _out, err, status = Open3.capture3(*args)
    [ status.success?, err ]
  end

  # Parse a samtools .fai into { sequence_name => length }.
  def rf_fai_lengths(fai_path)
    File.foreach(fai_path).each_with_object({}) do |line, h|
      name, len, = line.split("\t")
      h[name] = len.to_i
    end
  end

  # ── export ─────────────────────────────────────────────────────────────────

  desc "Export chromosome sequence to bgzip'd per-genome reference FASTA + verify + record path"
  task export: :environment do
    ENV["RF_TASK"] = "export"
    rf_check_tools!

    force  = ENV["FORCE"].present?
    wrap   = rf_wrap_width
    limit  = ENV["LIMIT"].presence&.to_i

    scope = Genome.all
    scope = scope.where(accession_number: ENV["ACCESSION"]) if ENV["ACCESSION"].present?
    scope = scope.order(:accession_number)

    exported = skipped = failed = 0
    total_bytes = 0
    processed = 0

    puts "Exporting reference FASTAs (wrap=#{wrap}, force=#{force})"
    puts "  bgzip=#{rf_bgzip_bin}  samtools=#{rf_samtools_bin}"
    puts "  genomes root=#{rf_genomes_root}"
    puts ""

    scope.find_each do |genome|
      break if limit && processed >= limit
      processed += 1

      acc = genome.accession_number

      # Skip already-exported genomes so a re-run resumes where it left off.
      if !force && genome.reference_fasta_path.present? && File.exist?(genome.reference_fasta_path.to_s)
        skipped += 1
        next
      end

      # Two-pass to keep memory bounded: pull only metadata now (no sequence),
      # then fetch each chromosome's sequence one at a time below.
      chrom_meta = genome.chromosomes.order(:chr_accession).pluck(:id, :chr_accession, :sequence_length)
      if chrom_meta.empty?
        puts "  #{acc}: no chromosomes — skipping"
        skipped += 1
        next
      end

      dir = rf_genome_dir(genome)
      FileUtils.mkdir_p(dir)
      fna_path = dir.join("#{acc}.fna").to_s
      gz_path  = "#{fna_path}.gz"
      fai_path = "#{gz_path}.fai"

      begin
        blank_contig = nil
        File.open(fna_path, "w") do |f|
          chrom_meta.each do |id, chr_accession, _len|
            seq = Chromosome.where(id: id).pick(:sequence).to_s
            if seq.empty?
              blank_contig = chr_accession
              break
            end
            f << ">" << chr_accession << "\n"
            # Slice into fixed-width lines. samtools faidx requires a consistent
            # line width within a record; slicing (not gsub) keeps peak memory at
            # one chromosome's sequence, not a second full copy.
            i = 0
            n = seq.length
            while i < n
              f << seq[i, wrap] << "\n"
              i += wrap
            end
            seq = nil # release before the next contig
          end
        end

        # A reference must be complete — a missing contig would make bcftools
        # fail REF checks later. Refuse rather than record a partial FASTA.
        if blank_contig
          File.delete(fna_path) if File.exist?(fna_path)
          puts "  #{acc}: FAIL — chromosome #{blank_contig} has no stored sequence"
          failed += 1
          next
        end

        # bgzip (block-compressed → seekable) then faidx.
        ok, err = rf_run(rf_bgzip_bin, "-f", fna_path)
        raise "bgzip failed: #{err}" unless ok
        ok, err = rf_run(rf_samtools_bin, "faidx", gz_path)
        raise "samtools faidx failed: #{err}" unless ok

        # Verify: every contig present, every length equal to the DB's.
        fai = rf_fai_lengths(fai_path)
        problems = []
        problems << "record count #{fai.size} != #{chrom_meta.size} chromosomes" if fai.size != chrom_meta.size
        chrom_meta.each do |_id, chr_accession, db_len|
          got = fai[chr_accession]
          if got.nil?
            problems << "#{chr_accession} missing from FASTA"
          elsif db_len && db_len.to_i != got
            problems << "#{chr_accession} length #{got} != DB #{db_len}"
          end
        end

        unless problems.empty?
          [ gz_path, fai_path, "#{gz_path}.gzi" ].each { |p| File.delete(p) if File.exist?(p) }
          puts "  #{acc}: FAIL — #{problems.first(3).join('; ')}"
          failed += 1
          next
        end

        md5   = Digest::MD5.file(gz_path).hexdigest
        bytes = File.size(gz_path)
        genome.update!(
          reference_fasta_path: gz_path,
          reference_fai_path:   fai_path,
          reference_fasta_md5:  md5,
        )
        total_bytes += bytes
        exported += 1
        puts "  #{acc}: OK — #{chrom_meta.size} contigs, #{ActiveSupport::NumberHelper.number_to_human_size(bytes)}"
      rescue => e
        [ fna_path, gz_path, fai_path, "#{gz_path}.gzi" ].each { |p| File.delete(p) if File.exist?(p) }
        puts "  #{acc}: ERROR — #{e.message}"
        failed += 1
      end
    end

    puts ""
    puts "Done. exported=#{exported} skipped=#{skipped} failed=#{failed}"
    puts "Wrote #{ActiveSupport::NumberHelper.number_to_human_size(total_bytes)} of bgzip'd FASTA this run."
    puts "Re-run to resume (already-exported genomes are skipped). Investigate any FAIL/ERROR above before purging the DB column." if failed.positive?
  end

  # ── verify ───────────────────────────────────────────────────────────────
  # The gate to run before dropping the DB column: confirms every recorded FASTA
  # exists and its per-contig lengths still match the database. Read-only.

  desc "Re-verify recorded reference FASTAs against the DB (no rewrite). [ACCESSION=]"
  task verify: :environment do
    ENV["RF_TASK"] = "verify"
    rf_check_tools!

    scope = Genome.where.not(reference_fasta_path: nil)
    scope = scope.where(accession_number: ENV["ACCESSION"]) if ENV["ACCESSION"].present?

    ok_count = bad_count = 0
    scope.order(:accession_number).find_each do |genome|
      acc  = genome.accession_number
      path = genome.reference_fasta_path.to_s
      fai  = genome.reference_fai_path.presence || "#{path}.fai"

      unless File.exist?(path)
        puts "  #{acc}: MISSING FASTA at #{path}"
        bad_count += 1
        next
      end
      unless File.exist?(fai)
        # Rebuild the index if only it is missing, then check.
        ok, err = rf_run(rf_samtools_bin, "faidx", path)
        (puts "  #{acc}: cannot build .fai — #{err}"; bad_count += 1; next) unless ok
      end

      lengths  = rf_fai_lengths(fai)
      expected = genome.chromosomes.order(:chr_accession).pluck(:chr_accession, :sequence_length)
      problems = []
      problems << "record count #{lengths.size} != #{expected.size} chromosomes" if lengths.size != expected.size
      expected.each do |chr_accession, db_len|
        got = lengths[chr_accession]
        if got.nil?
          problems << "#{chr_accession} missing"
        elsif db_len && db_len.to_i != got
          problems << "#{chr_accession} length #{got} != DB #{db_len}"
        end
      end

      if problems.empty?
        ok_count += 1
      else
        puts "  #{acc}: MISMATCH — #{problems.first(3).join('; ')}"
        bad_count += 1
      end
    end

    puts ""
    puts "Verified OK: #{ok_count}   problems: #{bad_count}"
    puts "All recorded FASTAs verify against the database." if bad_count.zero? && ok_count.positive?
  end

  # ── status ───────────────────────────────────────────────────────────────

  desc "Show export progress across all genomes"
  task status: :environment do
    total       = Genome.count
    with_chroms = Genome.where(id: Chromosome.select(:genome_id).distinct).count
    exported    = Genome.where.not(reference_fasta_path: nil).count
    missing     = Genome.where.not(reference_fasta_path: nil)
                        .where.not(reference_fasta_path: "")
                        .select { |g| !File.exist?(g.reference_fasta_path.to_s) }.size
    pending     = with_chroms - exported

    puts "Genomes:            #{total}"
    puts "  with chromosomes: #{with_chroms}"
    puts "  FASTA recorded:   #{exported}"
    puts "  still pending:    #{pending}"
    puts "  recorded-but-missing-on-disk: #{missing}" if missing.positive?
    puts ""
    if pending.zero? && with_chroms.positive?
      puts "All genomes exported. Run `rake reference_fasta:verify`, then the drop-column migration."
    else
      puts "Run `rake reference_fasta:export` to continue."
    end
  end
end
