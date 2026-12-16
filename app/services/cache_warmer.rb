require "net/http"

# Requests the pages a first-time visitor opens, and the API calls those pages
# make, once after a deploy (`rake site:warm`, run by Capistrano's deploy:warm).
#
# A fresh Puma has empty per-process caches and PostgreSQL has not read the
# example run's rows for a while, so the first visit to the VCF example after a
# deploy took 24.7 s where later ones take about 4. A reviewer who opens it
# then is that first visitor. The list mirrors what the pages request
# (SubmissionResults, CanonicalVariantResults, CanonicalGenomeMap); a path that
# drifts only warms less, it never fails anything.
#
# It never raises: every failure is a line in the report, because a cold cache
# is a slow page, not a reason to fail a deploy that has already gone live.
class CacheWarmer
  Result = Struct.new(:path, :status, :seconds, :error, keyword_init: true) do
    def ok? = error.nil? && status.to_i.between?(200, 399)
  end

  FORM_PAGES = %w[/ /annotate /variants].freeze
  CANDIDATE_PAGE = 50 # CanonicalVariantResults' perPage

  def self.base_url
    ENV["WARM_BASE_URL"].presence ||
      "https://#{ENV.fetch('APP_HOSTS', ENV.fetch('APP_HOST', 'euglid.ca')).split(',').map(&:strip).reject(&:blank?).first}"
  end

  def initialize(base_url: self.class.base_url, timeout: 90)
    @base = URI(base_url)
    @timeout = timeout
  end

  def paths
    FORM_PAGES + fasta_paths + vcf_paths + eukaryote_vcf_paths
  end

  def run(paths = self.paths)
    paths.map { |path| fetch(path) }
  end

  private

  def fasta_paths
    job_id = ExampleResult.job_id_for("fasta")
    return [] if job_id.blank?

    [ "/results/#{job_id}", "/api/jobs/#{job_id}", "/api/uploads/#{job_id}/genes" ]
  end

  def vcf_paths
    job_id = ExampleResult.job_id_for("vcf")
    return [] if job_id.blank?

    paths = [ "/variants/#{job_id}", "/api/jobs/#{job_id}/analysis_run", "/api/gene_panels" ]
    run = Job.find_by(job_id: job_id)&.then { |job| AnalysisRun.where(job_id: job.id).order(:id).last }
    return paths unless run

    base = "/api/analysis_runs/#{run.id}"
    paths + [
      "#{base}/variants?scope=candidates&page=1&per_page=#{CANDIDATE_PAGE}",
      "#{base}/leading_candidates",
      "#{base}/clinvar_changes",
      "#{base}/map/candidates/manifest"
    ]
  end

  # The other-eukaryote example's first answers: the summary, the density strip
  # and the map read the run's Parquet tables, and the first DuckDB query of a
  # cold result is the slow one.
  def eukaryote_vcf_paths
    job_id = ExampleResult.job_id_for("eukaryote_vcf")
    return [] if job_id.blank?

    base = "/api/eukaryote_variants/#{job_id}"
    [ "/variants/#{job_id}", base, "#{base}/density", "#{base}/map/manifest" ]
  end

  GATEWAY = [ 502, 503, 504 ].freeze
  RETRY_DELAY = 5

  # One retry after a gateway answer or no answer: Puma's unit is Type=notify, so
  # it is up when the restart returns, but nginx may still hold a stale upstream.
  def fetch(path)
    result = fetch_once(path)
    return result if result.ok? || !(result.error || GATEWAY.include?(result.status))

    sleep RETRY_DELAY
    fetch_once(path)
  end

  def fetch_once(path)
    started = Process.clock_gettime(Process::CLOCK_MONOTONIC)
    uri = @base.dup
    uri.path, uri.query = path.split("?", 2)
    response = Net::HTTP.start(uri.host, uri.port, use_ssl: uri.scheme == "https",
                               open_timeout: 10, read_timeout: @timeout) do |http|
      http.request(Net::HTTP::Get.new(uri, "User-Agent" => "EUGLID cache warm-up", "Accept" => "*/*"))
    end
    Result.new(path: path, status: response.code.to_i, seconds: elapsed(started))
  rescue StandardError => e
    Result.new(path: path, seconds: elapsed(started), error: "#{e.class}: #{e.message}")
  end

  def elapsed(started) = (Process.clock_gettime(Process::CLOCK_MONOTONIC) - started).round(2)
end
