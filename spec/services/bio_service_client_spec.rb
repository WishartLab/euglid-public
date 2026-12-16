require "rails_helper"

RSpec.describe BioServiceClient do
  around do |example|
    saved = ENV.values_at("BIO_SERVICE_URL", "BIO_SERVICE_PIPELINE_URL")
    ENV["BIO_SERVICE_URL"] = "http://127.0.0.1:8000"
    ENV["BIO_SERVICE_PIPELINE_URL"] = nil
    begin
      example.run
    ensure
      ENV["BIO_SERVICE_URL"], ENV["BIO_SERVICE_PIPELINE_URL"] = saved
    end
  end

  describe ".connection" do
    it "dials BIO_SERVICE_URL by default" do
      expect(described_class.connection.url_prefix.to_s).to eq("http://127.0.0.1:8000/")
    end

    it "dials the given url instead when one is passed" do
      conn = described_class.connection(url: "http://192.168.66.2:8000")
      expect(conn.url_prefix.to_s).to eq("http://192.168.66.2:8000/")
    end

    # The read timeout of the Net::HTTP that carries a real request to a local
    # server, which answers at once.
    def read_timeout_for(timeout)
      server = TCPServer.new("127.0.0.1", 0)
      responder = Thread.new do
        client = server.accept
        client.readpartial(65_536)
        client.write("HTTP/1.1 200 OK\r\nContent-Type: application/json\r\nContent-Length: 2\r\n" \
                     "Connection: close\r\n\r\n{}")
        client.close
      end
      used = []
      allow(Net::HTTP).to receive(:new).and_wrap_original do |original, *args|
        original.call(*args).tap { |http| used << http }
      end
      described_class.post("/x", {}, timeout: timeout, url: "http://127.0.0.1:#{server.addr[1]}")
      used.last.read_timeout
    ensure
      responder&.join(5)
      server&.close
    end

    # Net::HTTP reads an unset timeout as 60 seconds, so nil has to be cleared on it.
    it "waits without a read timeout when told to wait however long it takes" do
      expect(read_timeout_for(nil)).to be_nil
    end

    it "keeps a read timeout it was given" do
      expect(read_timeout_for(3600)).to eq(3600)
    end
  end

  describe ".pipeline_url" do
    it "is the bioservice itself when no pipeline host is configured" do
      expect(described_class.pipeline_url).to eq("http://127.0.0.1:8000")
    end

    it "is the pipeline host when one is configured" do
      ENV["BIO_SERVICE_PIPELINE_URL"] = "http://192.168.66.2:8000"
      expect(described_class.pipeline_url).to eq("http://192.168.66.2:8000")
    end
  end

  describe ".portable_path" do
    # A release directory whose data/uploads links into the shared data directory,
    # the way Capistrano's linked_dirs lay one out.
    around do |example|
      Dir.mktmpdir do |dir|
        @shared = File.join(dir, "shared", "uploads", "job_1")
        FileUtils.mkdir_p(@shared)
        File.write(File.join(@shared, "upload.fa"), ">c1\nACGT\n")
        FileUtils.mkdir_p(File.join(dir, "release", "data"))
        File.symlink(File.join(dir, "shared", "uploads"), File.join(dir, "release", "data", "uploads"))
        @release = File.join(dir, "release", "data", "uploads", "job_1")
        example.run
      end
    end

    it "resolves a path through the release's links to its real location" do
      expect(described_class.portable_path(File.join(@release, "upload.fa")))
        .to eq(File.realpath(File.join(@shared, "upload.fa")))
    end

    it "resolves a file that does not exist yet through its directory" do
      expect(described_class.portable_path(File.join(@release, "comparison.json")))
        .to eq(File.join(File.realpath(@shared), "comparison.json"))
    end

    it "resolves a work directory whose job directory does not exist yet" do
      expect(described_class.portable_path(File.join(File.dirname(@release), "job_2", "norm")))
        .to eq(File.join(File.realpath(File.dirname(@shared)), "job_2", "norm"))
    end

    it "leaves a path with nothing to resolve unchanged, for the bioservice to report" do
      expect(described_class.portable_path("/no/such/dir/upload.fa")).to eq("/no/such/dir/upload.fa")
      expect(described_class.portable_path(nil)).to be_nil
    end
  end

  describe "the other-eukaryote pipeline" do
    let(:bundle) { double(manifest_path: "/refs/bundle.json", digest: "abc") }
    let(:job) do
      double(job_id: "job_1", genome_file_path: "/no/such/dir/calls.vcf",
             variant_reference_bundle: bundle, eukaryote_options: {})
    end

    it "runs on the pipeline host" do
      ENV["BIO_SERVICE_PIPELINE_URL"] = "http://192.168.66.2:8000"
      allow(described_class).to receive(:post).and_return("success" => true)

      described_class.process_eukaryote_vcf(job)

      expect(described_class).to have_received(:post).with(
        "/process/eukaryote-vcf", hash_including(job_id: "job_1", bundle_manifest: "/refs/bundle.json",
                                                 max_records: VcfUploadPolicy.eukaryote_max_records),
        url: "http://192.168.66.2:8000"
      )
    end

    # Reads are answered beside the files, on this host; building tables and
    # writing exports are batch work for the pipeline host.
    it "reads results here and upgrades or exports them on the pipeline host" do
      ENV["BIO_SERVICE_PIPELINE_URL"] = "http://192.168.66.2:8000"
      allow(job).to receive(:variant_manifest_path).and_return("/no/such/dir/eukaryote/manifest.json")
      allow(described_class).to receive(:post).and_return("success" => true)

      described_class.eukaryote_result("map/variants", job, filters: { "impact" => "HIGH" }, abs_start: 3, abs_end: nil)
      described_class.upgrade_eukaryote_result(job)
      described_class.export_eukaryote_selection(double(id: 7, job: job, query_filters: { "gene" => "PAU8" }))

      expect(described_class).to have_received(:post).with(
        "/variants/eukaryote/results/map/variants",
        { job_id: "job_1", manifest_path: "/no/such/dir/eukaryote/manifest.json", filters: { "impact" => "HIGH" }, abs_start: 3 },
        timeout: BioServiceClient::RESULT_TIMEOUT)
      expect(described_class).to have_received(:post).with(
        "/variants/eukaryote/results/upgrade", hash_including(job_id: "job_1"), url: "http://192.168.66.2:8000")
      expect(described_class).to have_received(:post).with(
        "/variants/eukaryote/results/export", hash_including(selection_id: 7, filters: { "gene" => "PAU8" }),
        url: "http://192.168.66.2:8000")
    end
  end

  describe "submission comparisons" do
    it "queues them on the pipeline host and asks it how they stand" do
      ENV["BIO_SERVICE_PIPELINE_URL"] = "http://192.168.66.2:8000"
      allow(described_class).to receive(:post).and_return("state" => "queued")
      allow(described_class).to receive(:get).and_return("state" => "running")

      described_class.queue_comparison(job_id: "job_1", attempt: 1)
      described_class.comparison_state("job_1")

      expect(described_class).to have_received(:post).with(
        "/comparative/submissions", { job_id: "job_1", attempt: 1 }, timeout: 60, url: "http://192.168.66.2:8000")
      expect(described_class).to have_received(:get).with(
        "/comparative/submissions/job_1", timeout: 30, url: "http://192.168.66.2:8000")
    end

    it "cancels them on the pipeline host" do
      ENV["BIO_SERVICE_PIPELINE_URL"] = "http://192.168.66.2:8000"
      allow(described_class).to receive(:post).and_return("state" => "cancelled")

      expect(described_class.cancel_comparison("job_1")).to eq("state" => "cancelled")
      expect(described_class).to have_received(:post).with(
        "/comparative/submissions/job_1/cancel", {}, timeout: 30, url: "http://192.168.66.2:8000")
    end
  end

  # What a caller can tell apart: the bioservice's own explanation of an error,
  # a bioservice that answered too slowly, and one that could not be reached.
  describe "errors" do
    let(:stubs) { Faraday::Adapter::Test::Stubs.new }

    before do
      conn = Faraday.new(url: "http://127.0.0.1:8000") do |f|
        f.request :json
        f.response :json, content_type: /\bjson$/
        f.adapter :test, stubs
      end
      allow(described_class).to receive(:connection).and_return(conn)
    end

    it "keeps the bioservice's detail, so a caller can pass on words written for the submitter" do
      stubs.post("/comparative/jobs") do
        [ 504, { "Content-Type" => "application/json" },
          { detail: "The selected reference stores no gene annotation" }.to_json ]
      end

      expect { described_class.post("/comparative/jobs", {}) }.to raise_error(described_class::Error) { |error|
        expect(error.status).to eq(504)
        expect(error.detail).to eq("The selected reference stores no gene annotation")
      }
    end

    it "has no detail when the answer carried none" do
      stubs.post("/x") { [ 500, { "Content-Type" => "text/plain" }, "Internal Server Error" ] }

      expect { described_class.post("/x", {}) }.to raise_error(described_class::Error) { |error|
        expect(error.detail).to be_nil
      }
    end

    it "says the bioservice timed out when it answered too slowly" do
      stubs.post("/x") { raise Faraday::TimeoutError, "Net::ReadTimeout" }

      expect { described_class.post("/x", {}) }.to raise_error(described_class::TimedOut, /timed out/)
    end

    it "says it is unavailable, not that it timed out, when it could not be reached" do
      stubs.post("/x") { raise Faraday::ConnectionFailed, "connection refused" }

      expect { described_class.post("/x", {}) }.to raise_error(described_class::Unavailable) { |error|
        expect(error).not_to be_a(described_class::TimedOut)
      }
    end
  end

  # A deploy restarts the bioservice; a worker that calls it in those seconds
  # finds nothing listening. Such a request never reached the service, so it
  # is safe to send again.
  describe ".retrying_refused_connections" do
    def refused = Faraday::ConnectionFailed.new(Errno::ECONNREFUSED.new("connect(2) for 127.0.0.1:8000"))

    it "sends a refused request again, waiting longer each time, until the service answers" do
      waits = []
      attempts = 0

      result = described_class.retrying_refused_connections(wait: 180, sleeper: ->(s) { waits << s }) do
        attempts += 1
        raise refused if attempts < 4

        :answered
      end

      expect(result).to eq(:answered)
      expect(waits).to eq([ 2, 4, 8 ])
    end

    it "gives up once the wait is spent" do
      waits = []

      expect {
        described_class.retrying_refused_connections(wait: 20, sleeper: ->(s) { waits << s }) { raise refused }
      }.to raise_error(Faraday::ConnectionFailed)
      expect(waits).to eq([ 2, 4, 8 ])
    end

    it "never repeats a request that may have reached the service" do
      attempts = 0
      reset = Faraday::ConnectionFailed.new(Errno::ECONNRESET.new("reset by peer"))

      expect {
        described_class.retrying_refused_connections(wait: 180, sleeper: ->(_) { }) { attempts += 1; raise reset }
      }.to raise_error(Faraday::ConnectionFailed)
      expect(attempts).to eq(1)
    end

    it "waits only in a Sidekiq worker, never in a web request" do
      allow(Sidekiq).to receive(:server?).and_return(false)
      stubs = Faraday::Adapter::Test::Stubs.new
      stubs.post("/x") { raise refused }
      allow(described_class).to receive(:connection).and_return(Faraday.new { |f| f.adapter :test, stubs })
      expect(described_class).not_to receive(:sleep)

      expect { described_class.post("/x", {}) }.to raise_error(described_class::Unavailable)
    end

    it "waits in a Sidekiq worker, so a job outlasts a bioservice restart" do
      allow(Sidekiq).to receive(:server?).and_return(true)
      attempts = 0
      stubs = Faraday::Adapter::Test::Stubs.new
      stubs.post("/x") do
        attempts += 1
        raise refused if attempts == 1

        [ 200, { "Content-Type" => "application/json" }, '{"ok":true}' ]
      end
      allow(described_class).to receive(:connection).and_return(Faraday.new { |f|
        f.response :json, content_type: /\bjson$/
        f.adapter :test, stubs
      })
      allow(described_class).to receive(:sleep)

      expect(described_class.post("/x", {})).to eq("ok" => true)
      expect(attempts).to eq(2)
    end
  end

  describe ".normalize_vcf" do
    before { allow(described_class).to receive(:post).and_return("success" => true) }

    it "runs on the pipeline host, sending real paths it can open" do
      ENV["BIO_SERVICE_PIPELINE_URL"] = "http://192.168.66.2:8000"
      allow(described_class).to receive(:portable_path) { |path| path && "/shared#{path}" }

      described_class.normalize_vcf(inputs: [ { path: "/up/mother.vcf.gz", role: "mother" } ],
                                    work_dir: "/up/merge", reference: "/ref/GRCh38.fa",
                                    region: "chr1:1-100")

      expect(described_class).to have_received(:post).with(
        "/process/vcf-normalize",
        { inputs: [ { path: "/shared/up/mother.vcf.gz", role: "mother" } ], work_dir: "/shared/up/merge",
          reference: "/shared/ref/GRCh38.fa", region: "chr1:1-100" },
        url: "http://192.168.66.2:8000"
      )
    end

    # The bioservice reads absent keys as its defaults: its own reference, the REF
    # check on, and no role meaning a single file.
    it "leaves out what was not given" do
      described_class.normalize_vcf(inputs: [ { path: "/no/such/dir/in.vcf" } ],
                                    work_dir: "/no/such/dir/norm")

      expect(described_class).to have_received(:post).with(
        "/process/vcf-normalize",
        { inputs: [ { path: "/no/such/dir/in.vcf" } ], work_dir: "/no/such/dir/norm" },
        url: "http://127.0.0.1:8000"
      )
    end

    # A companion file rides with the input it belongs to; a liftover is asked for
    # by naming the source build, and only GRCh37 is ever sent.
    it "sends each input's copy-number and SV files, and a GRCh37 source build" do
      described_class.normalize_vcf(inputs: [ { path: "/no/such/dir/in.vcf", structural_paths: [ "/no/such/dir/in.cnv.vcf" ],
                                                 mitochondrial_path: "/no/such/dir/in.mt.vcf" } ],
                                    work_dir: "/no/such/dir/norm", source_build: "GRCh37")

      expect(described_class).to have_received(:post).with(
        "/process/vcf-normalize",
        { inputs: [ { path: "/no/such/dir/in.vcf", structural_paths: [ "/no/such/dir/in.cnv.vcf" ],
                      mitochondrial_path: "/no/such/dir/in.mt.vcf" } ],
          work_dir: "/no/such/dir/norm", source_build: "GRCh37" },
        url: "http://127.0.0.1:8000"
      )
    end

    it "says so when the REF check is to be skipped" do
      described_class.normalize_vcf(inputs: [ { path: "/no/such/dir/in.vcf" } ],
                                    work_dir: "/no/such/dir/norm", check_ref: false)

      expect(described_class).to have_received(:post).with(
        "/process/vcf-normalize", hash_including(check_ref: false), url: "http://127.0.0.1:8000"
      )
    end
  end

  describe "Helixer" do
    around do |example|
      saved = ENV["HELIXER_SERVICE_URL"]
      ENV["HELIXER_SERVICE_URL"] = "http://192.168.66.3:8000"
      example.run
    ensure
      ENV["HELIXER_SERVICE_URL"] = saved
    end

    let(:seam) { Rails.root.join("spec/fixtures/helixer_seam") }

    it "queues a prediction on the Helixer service with what the bioservice takes (the seam fixture)" do
      allow(described_class).to receive(:post).and_return({ "state" => "queued" })
      described_class.queue_helixer(job_id: "job_0123456789ab", attempt: 1, lineage: "fungi",
                                    upload_fasta_path: "/data/uploads/job_0123456789ab/genome.fasta",
                                    out_dir: "/data/uploads/job_0123456789ab")
      sent = JSON.parse(File.read(seam.join("queue_request.json")))
      expect(described_class).to have_received(:post) do |path, payload, **options|
        expect(path).to eq("/helixer/submissions")
        expect(payload.deep_stringify_keys).to eq(sent)
        expect(options).to eq(timeout: 60, url: "http://192.168.66.3:8000")
      end
    end

    it "asks BIO_SERVICE_URL, not HELIXER_SERVICE_URL, to add the predictions" do
      allow(described_class).to receive(:post).and_return({ "success" => true })
      described_class.merge_helixer(job_id: "job_0123456789ab", upload_dir: "/data/uploads/job_0123456789ab",
                                    upload_fasta_path: "/data/uploads/job_0123456789ab/genome.fasta")
      sent = JSON.parse(File.read(seam.join("merge_request.json")))
      expect(described_class).to have_received(:post) do |path, payload, **options|
        expect(path).to eq("/process/helixer-merge")
        expect(payload.deep_stringify_keys).to eq(sent)
        expect(options[:url]).to eq("http://127.0.0.1:8000")
      end
    end

    it "checks and cancels on the Helixer service" do
      allow(described_class).to receive(:get).and_return({ "state" => "running" })
      allow(described_class).to receive(:post).and_return({ "state" => "running" })
      described_class.helixer_state("job_0123456789ab")
      described_class.cancel_helixer("job_0123456789ab")
      expect(described_class).to have_received(:get)
        .with("/helixer/submissions/job_0123456789ab", timeout: 30, url: "http://192.168.66.3:8000")
      expect(described_class).to have_received(:post)
        .with("/helixer/submissions/job_0123456789ab/cancel", {}, timeout: 30, url: "http://192.168.66.3:8000")
    end

    it "refuses to call a Helixer service that is not configured" do
      ENV["HELIXER_SERVICE_URL"] = ""
      expect(described_class.helixer_url).to be_nil
      expect { described_class.helixer_state("job_0123456789ab") }.to raise_error(BioServiceClient::NotConfigured)
    end
  end
end
