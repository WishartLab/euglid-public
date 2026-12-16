# Resolves the deliberately public, precomputed demonstration results: one per
# submission form.
#
# These are existing completed jobs, not templates for cloning. Reusing them
# avoids uploading the bundled FASTA/VCF again and, for the VCF example, avoids
# duplicating millions of result rows or rebuilding its artifact set per click.
# Only the explicitly configured ids are public; a filename match is never
# sufficient because filenames are supplied by users.
class ExampleResult
  class Unavailable < StandardError; end

  CONFIG = {
    "fasta" => {
      env: "EXAMPLE_FASTA_JOB_ID",
      default_job_id: "job_04c81e561b0d",
      job_types: %w[file],
      required_artifacts: %w[comparison.json comparison.metadata.json]
    },
    "vcf" => {
      env: "EXAMPLE_VCF_JOB_ID",
      default_job_id: "job_0a0d1213994d",
      job_types: %w[vcf_file annotated_table],
      required_artifacts: %w[
        variants.manifest.json
        variants.default_subset.json
        variants_density.json
        variants.table.json
        variants.normalized.vcf.gz
        variants.normalized.vcf.gz.tbi
      ]
    },
    # No built-in id: outside production the form shows no example button until
    # EXAMPLE_EUKARYOTE_VCF_JOB_ID names a finished run.
    "eukaryote_vcf" => {
      env: "EXAMPLE_EUKARYOTE_VCF_JOB_ID",
      default_job_id: nil,
      job_types: %w[eukaryote_vcf],
      required_artifacts: []
    }
  }.freeze

  # What a processed example is, shown on its results page. Keyed by the job it
  # describes, so pointing EXAMPLE_VCF_JOB_ID at another run never shows it there.
  NOTES = {
    "job_75badd4a7513" =>
      "This is the 1000 Genomes CEPH trio (NA12878, a daughter, with both parents: NA12891 and NA12892), " \
      "public data called by DRAGEN 3.7.6, with the daughter's copy-number, structural-variant and repeat " \
      "files. One pathogenic KCNQ2 variant (ClinVar 21767) and an epilepsy phenotype were added to it so that " \
      "every part of this page has something to show. NA12878 is not a patient, and the finding is constructed.",
    "job_37cded9cf4cd" =>
      "These are six Arabidopsis thaliana accessions from the 1001 Genomes Project: Col-0 (the reference line), " \
      "Ler-1, the Cape Verde and Canary Islands relicts Cvi-0 and Can-0, Bur-0 and Kas-1, at every site where at " \
      "least one of them differs from TAIR10 (1,835,016 records). The accessions are inbred, so their calls are " \
      "homozygous. Only the sample names (1001 Genomes ids) and the 1,135-accession total depth were changed; " \
      "genotypes, quality and depth are as published."
  }.freeze

  class << self
    def fetch!(kind, uploads_root: Rails.root.join("data", "uploads"))
      key = normalize_kind(kind)
      job = Job.find_by(job_id: job_id_for(key))
      validate!(job, key, uploads_root: uploads_root)
    end

    def validate!(job, kind, uploads_root: Rails.root.join("data", "uploads"))
      key = normalize_kind(kind)
      config = CONFIG.fetch(key)
      raise Unavailable, "The #{key.upcase} example job is missing" unless job
      unless job.completed? && config[:job_types].include?(job.job_type)
        raise Unavailable, "The #{key.upcase} example job is not a completed #{key.upcase} result"
      end

      if key == "fasta" && (job.result_accession.blank? || job.comparison_status != "completed")
        raise Unavailable, "The FASTA example comparison is incomplete"
      end

      # An other-eukaryote result is the manifest and the tables it lists, read
      # through EukaryoteVariantArtifacts like any other run of that kind. One in
      # the old format would be upgraded on the visitor's first click, which is
      # minutes of waiting on a page meant to show the site at its quickest.
      return eukaryote_example!(job) if key == "eukaryote_vcf"

      # Canonical VCF results live in PostgreSQL and need no legacy files; the
      # published trio example is one of these. A demo without an analysis_run is
      # artifact-backed, so verify every file its interactive viewer reads before
      # sending a visitor there.
      if key != "vcf" || job.analysis_run.nil?
        directory = Pathname.new(uploads_root).join(job.job_id)
        missing = config[:required_artifacts].reject do |filename|
          path = directory.join(filename)
          File.file?(path) && File.size?(path)
        end
        if missing.any?
          raise Unavailable, "The #{key.upcase} example is missing stored result artifacts"
        end
      end

      job
    end

    def public_job?(job)
      return false unless job&.completed?

      CONFIG.any? do |kind, config|
        job.job_id.to_s == job_id_for(kind) && config[:job_types].include?(job.job_type)
      end
    end

    def note_for(job)
      NOTES[job.job_id.to_s] if public_job?(job)
    end

    def public_job_ids
      CONFIG.keys.filter_map { |kind| job_id_for(kind).presence }.uniq
    end

    # Whether a form should offer its example: only once a run is configured.
    def configured?(kind)
      job_id_for(kind).present?
    end

    def path_for(kind)
      "/examples/#{normalize_kind(kind)}/results"
    end

    def job_id_for(kind)
      config = CONFIG.fetch(normalize_kind(kind))
      configured = ENV[config[:env]].presence
      return configured if configured
      return nil if Rails.env.production?

      config[:default_job_id]
    end

    private

    def eukaryote_example!(job)
      unless EukaryoteVariantArtifacts.new(job).upgraded?
        raise Unavailable, "The EUKARYOTE_VCF example predates the result tables"
      end

      job
    rescue EukaryoteVariantArtifacts::Unavailable => e
      raise Unavailable, "The EUKARYOTE_VCF example result is unavailable: #{e.message}"
    end

    def normalize_kind(kind)
      key = kind.to_s.downcase
      raise Unavailable, "Unknown example result" unless CONFIG.key?(key)

      key
    end
  end
end
