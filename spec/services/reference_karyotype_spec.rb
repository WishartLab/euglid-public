require "rails_helper"

RSpec.describe ReferenceKaryotype do
  let(:service) { described_class.new }
  let(:genome) { build_stubbed(:genome, accession_number: "GCF_000001635.27", paired_accession: "GCA_000001635.9", species: "Mus musculus") }
  let(:root) { "#{described_class::DOWNLOAD}/mm39" }
  let(:catalog) { { "mm39" => { "sourceName" => "Mouse (GCA_000001635.9)", "scientificName" => "Mus musculus" } } }
  let(:tsv) { "chr1\t0\t10\t\tgneg\nchr1\t10\t30\tqA1\tgneg\nchr1\t40\t60\tqA2\tgpos33\n" }

  before do
    allow(service).to receive(:fetch).with(described_class::CATALOG).and_return({ ucscGenomes: catalog }.to_json)
    allow(service).to receive(:fetch).with("#{root}/database/cytoBand.txt.gz").and_return(ActiveSupport::Gzip.compress(tsv))
    allow(service).to receive(:fetch).with("#{root}/bigZips/mm39.chrom.sizes").and_return("chr1\t90\n")
    allow(service).to receive(:fetch).with("#{root}/bigZips/mm39.chromAlias.txt").and_return("# ucsc\tgenbank\trefseq\nchr1\tCM000994.3\tNC_000067.7\n")
    allow(genome.chromosomes).to receive(:pluck).and_return([ [ "NC_000067.7", nil, 90, nil, nil, nil ] ])
  end

  it "discovers the paired assembly and persists checked intervals outside the release" do
    Dir.mktmpdir do |dir|
      allow(ENV).to receive(:[]).and_call_original
      allow(ENV).to receive(:[]).with("DATA_DIR").and_return(dir)
      data = service.collect(genome, service.database(genome))
      service.write(data)
      saved = described_class.read(genome.accession_number)
      expect(saved.dig("chromosomes", "NC_000067.7", "bands")).to eq([ [ 11, 30, "qA1", "gneg" ], [ 41, 60, "qA2", "gpos33" ] ])
      expect(saved["database"]).to eq("mm39")
      expect(saved["sha256"]).to match(/\A\h{64}\z/)
    end
  end

  it "accepts UCSC databases with a version in their name" do
    db = "mPanTro3_v2.0"
    allow(service).to receive(:fetch).with("#{described_class::DOWNLOAD}/#{db}/database/cytoBand.txt.gz")
      .and_return(ActiveSupport::Gzip.compress("chr1\t0\t90\t\tgneg\n"))
    expect { service.collect(genome, db) }.to raise_error(described_class::Unavailable, /no named/)
  end

  it "refuses inconsistent chromosome lengths and overlapping bands" do
    allow(service).to receive(:fetch).with("#{root}/bigZips/mm39.chrom.sizes").and_return("chr1\t70\n")
    expect { service.collect(genome, "mm39") }.to raise_error(/length mismatch/)
    expect { service.parse_bands(tsv + "chr1\t20\t25\tqB\tgneg\n") }.to raise_error(/Overlapping/)
  end

  it "skips chromosomes with different versioned accessions and unnamed-only tracks" do
    allow(genome.chromosomes).to receive(:pluck).and_return([ [ "NC_000067.6", nil, 90, nil, nil, nil ] ])
    expect { service.collect(genome, "mm39") }.to raise_error(described_class::Unavailable, /no matching/)
    allow(service).to receive(:fetch).with("#{root}/database/cytoBand.txt.gz").and_return(ActiveSupport::Gzip.compress("chr1\t0\t90\t\tgneg\n"))
    expect { service.collect(genome, "mm39") }.to raise_error(described_class::Unavailable, /no named/)
  end
end
