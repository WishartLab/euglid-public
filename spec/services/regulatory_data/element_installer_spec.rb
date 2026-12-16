require "rails_helper"
require "tmpdir"

RSpec.describe RegulatoryData::ElementInstaller do
  around do |example|
    Dir.mktmpdir do |dir|
      @root = Pathname.new(dir)
      @root.join("registry.bb").write("fixture")
      @hash = Digest::SHA256.hexdigest("fixture")
      @config = { "assembly" => "GRCh38", "element_count" => 2,
                  "sources" => [ { "id" => "registry", "sha256" => @hash, "label" => "Registry" } ] }
      example.run
    end
  end

  before do
    allow(RegulatoryData::Elements).to receive(:root).and_return(@root)
    allow(RegulatoryData::Elements).to receive(:config).and_return(@config)
    allow(RegulatoryData::Elements).to receive(:run).and_return("fieldCount: 14\nitemCount: 2\nDNase_maxZ\n\tchr17 0 83257441\n")
  end

  it "publishes a verified manifest and reuses immutable files on repeated installation" do
    2.times { described_class.new.run! }
    manifest = JSON.parse(@root.join("manifest.json").read)
    expect(manifest["chromosomes"]).to eq("chr17" => 83_257_441)
    expect(manifest["sources"].first["file"]).to eq("registry-#{@hash}.bb")
    expect(@root.join(manifest["sources"].first["file"])).to exist
  end

  it "preserves the last manifest when the new snapshot fails validation" do
    @root.join("manifest.json").write("previous manifest")
    allow(RegulatoryData::Elements).to receive(:run).and_return("fieldCount: 15\nitemCount: 2\n")
    expect { described_class.new.run! }.to raise_error(/schema/)
    expect(@root.join("manifest.json").read).to eq("previous manifest")
  end

  it "refuses a corrupted immutable artifact" do
    @root.join("registry-#{@hash}.bb").write("corrupt")
    expect { described_class.new.run! }.to raise_error(/Checksum mismatch/)
    expect(@root.join("manifest.json")).not_to exist
  end
end
