require "rails_helper"

RSpec.describe PythonAnnotationClient do
  around do |example|
    saved = ENV.values_at("VARIANT_ANNOTATION_URL", "BIO_SERVICE_URL")
    ENV["BIO_SERVICE_URL"] = "http://127.0.0.1:8000"
    begin
      example.run
    ensure
      ENV["VARIANT_ANNOTATION_URL"], ENV["BIO_SERVICE_URL"] = saved
    end
  end

  let(:loci) { [ { key: 1, chrom: "chr1", pos: 10_000, ref: "A", alt: "G" } ] }

  describe ".base_url" do
    it "is the bioservice itself when no annotation host is configured" do
      ENV["VARIANT_ANNOTATION_URL"] = nil
      expect(described_class.base_url).to eq("http://127.0.0.1:8000")
    end

    it "treats a blank VARIANT_ANNOTATION_URL as unset" do
      ENV["VARIANT_ANNOTATION_URL"] = " "
      expect(described_class.base_url).to eq("http://127.0.0.1:8000")
    end

    it "is the annotation host when one is configured" do
      ENV["VARIANT_ANNOTATION_URL"] = "http://192.168.66.2:8000"
      expect(described_class.base_url).to eq("http://192.168.66.2:8000")
    end
  end

  context "with an annotation host configured" do
    before { ENV["VARIANT_ANNOTATION_URL"] = "http://192.168.66.2:8000" }

    it "sends annotation batches to that host" do
      allow(BioServiceClient).to receive(:post).and_return("results" => [], "sources" => {})

      described_class.annotate(loci: loci, run_id: 7)

      expect(BioServiceClient).to have_received(:post).with(
        "/variants/annotate", { loci: loci, run_id: 7 },
        timeout: described_class::ANNOTATE_TIMEOUT, url: "http://192.168.66.2:8000"
      )
    end

    # The ingest job's preflight asks this before hours of work, so it has to ask
    # the host that will actually do the annotating.
    it "checks health on that host" do
      allow(BioServiceClient).to receive(:get).and_return("usable" => [ "vep" ], "sources" => [])

      described_class.health

      expect(BioServiceClient).to have_received(:get).with(
        "/variants/health", timeout: described_class::HEALTH_TIMEOUT, url: "http://192.168.66.2:8000"
      )
    end

    it "reports an unreachable host as unreachable" do
      allow(BioServiceClient).to receive(:get)
        .and_raise(BioServiceClient::Unavailable, "Bio service unavailable: Connection refused")

      expect { described_class.health }
        .to raise_error(described_class::Error, /annotation service unreachable/)
    end
  end
end
