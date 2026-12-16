# On-disk cleanup for a job's upload directory.
#
# Every path here is guarded the same way: the directory's basename must be
# exactly the job's id (job_<hex>) and the path must live under an uploads
# path. A malformed, relocated, or attacker-influenced genome_file_path can
# therefore never point a delete at something unrelated.
#
# Shared by Api::JobsController#clear_queued, #cancel, and the reapers, so
# there is exactly one place that removes upload data.
module JobArtifacts
  module_function

  # Remove a job's entire upload directory (FASTA/VCF, signatures, comparison
  # artifacts — everything). Used when a job is abandoned or discarded.
  def remove!(job)
    dir = upload_dir(job)
    return false unless dir

    FileUtils.rm_rf(dir)
    true
  rescue => e
    Rails.logger.warn("JobArtifacts: could not remove #{dir.inspect} for #{job.job_id}: #{e.message}")
    false
  end

  # Remove only the uploaded FASTA and its sourmash signature, keeping the
  # comparison artifacts that the results page serves.
  #
  # The FASTA is the largest thing on disk and is dead weight once the
  # comparison exists: it is read by the scan, the sketch, and minimap2, and by
  # nothing afterwards. comparison.json is self-contained.
  #
  # Deliberately FASTA-only. A VCF upload must never be purged this way — the
  # variant viewer builds a VCFileProcessor against the uploaded file on *every*
  # query, so deleting it breaks the results page permanently.
  def purge_upload_fasta!(job)
    return false unless job.job_type == "file"

    dir = upload_dir(job)
    return false unless dir

    removed = false
    Dir.glob(File.join(dir, "genome.fasta*")).each do |path|
      File.delete(path)
      removed = true
    end
    removed
  rescue => e
    Rails.logger.warn("JobArtifacts: could not purge FASTA for #{job.job_id}: #{e.message}")
    false
  end

  # Purge the uploaded FASTA of a completed FASTA submission once nothing reads
  # it any more, and record when. Called by whichever of its readers stops
  # last: the comparison (ReferenceComparisonPollJob) or Helixer
  # (HelixerPollJob). Best-effort: a cleanup problem never fails a result.
  def reclaim_upload!(job)
    return false if job.upload_purged?
    return false unless purge_upload_fasta!(job)

    job.update!(upload_purged_at: Time.current)
    Rails.logger.info("JobArtifacts: reclaimed the uploaded FASTA of #{job.job_id}")
    true
  rescue => e
    Rails.logger.warn("JobArtifacts: upload cleanup failed for #{job.job_id}: #{e.message}")
    false
  end

  # Where job directories are made: UPLOADS_DIR, else Rails.root/data/uploads.
  #
  # Rails.root is the release directory's real path, so a job recorded under it
  # names that release. Capistrano removes a release after five newer deploys,
  # and every job recorded under it then pointed at a directory that was gone:
  # FASTA results lost their submission map and gene list, a human run its
  # source VCF (the annotated export, Exomiser, runs of homozygosity), and the
  # reapers deleted nothing. UPLOADS_DIR names the shared directory itself.
  def uploads_root
    Pathname.new(ENV["UPLOADS_DIR"].presence || Rails.root.join("data", "uploads").to_s)
  end

  # The directories a job directory may sit in, for guards that compare paths:
  # uploads_root and, for jobs recorded before it was used everywhere, the
  # current release's data/uploads.
  def upload_roots
    [ uploads_root, Rails.root.join("data", "uploads") ].map(&:expand_path).uniq
  end

  # A recorded file path, or the same file under uploads_root when the recorded
  # one no longer exists (a release removed since, see uploads_root). The part
  # from the job's own directory down is kept; nil stays nil.
  def locate(path, job)
    return path if path.blank? || File.exist?(path)

    tail = path.to_s[%r{/(#{Regexp.escape(job.job_id)}/.+)\z}, 1]
    return path unless tail

    moved = uploads_root.join(tail).to_s
    File.exist?(moved) ? moved : path
  end

  # The job's upload dir, or nil when the recorded path doesn't pass the guard.
  #
  # The nearest directory named for the job, because a normalized or merged
  # human VCF is recorded one level down (`uploads/<job>/norm/normalized.vcf.gz`,
  # `uploads/<job>/merge/merged.vcf.gz`), and reading only the file's own
  # directory found `merge` and removed nothing.
  def upload_dir(job)
    path = job.genome_file_path
    return unrecorded_upload_dir(job) if path.blank?

    dir = File.dirname(path)
    dir = File.dirname(dir) if %w[norm merge].include?(File.basename(dir))
    return nil unless File.basename(dir) == job.job_id && dir.include?("uploads")
    return dir if File.directory?(dir)

    # Recorded under a release that is gone (uploads_root); the directory itself
    # is in the shared uploads directory. A FASTA's own upload is purged after
    # the comparison, so the directory is looked for, not the file.
    moved = uploads_root.join(job.job_id).to_s
    File.directory?(moved) ? moved : dir
  end

  # The directory of a job that records no path. It is named for the job under
  # uploads_root, and exists before there is a path to record:
  #   - a trio sent as three files records none until they are merged, so one that
  #     failed or was cancelled before that left its three VCFs behind;
  #   - a FASTA submission named by accession downloads there first
  #     (GenomeAccessionFetch), and may be cancelled or expire meanwhile;
  #   - a server stopped in the middle of an upload recorded nothing.
  def unrecorded_upload_dir(job)
    return nil unless job.job_id.to_s.match?(/\Ajob_[0-9a-f]+\z/)

    dir = uploads_root.join(job.job_id).to_s
    dir if File.directory?(dir)
  end
  private_class_method :unrecorded_upload_dir
end
