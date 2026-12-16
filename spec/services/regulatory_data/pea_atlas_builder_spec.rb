require "rails_helper"
require "tmpdir"

RSpec.describe RegulatoryData::PeaAtlasBuilder do
  around { |example| Dir.mktmpdir { |dir| @root = Pathname(dir); example.run } }

  let(:sources) do
    %w[atlas tf_catalogue v1a_proteins].map do |id|
      { id: id, file: "#{id}.dat", md5: Digest::MD5.hexdigest("#{id} bytes"), url: "https://zenodo.org/#{id}" }
    end
  end
  let(:builder) do
    described_class.new(root: @root).tap do |b|
      allow(b).to receive(:python).and_return("python3")
      allow(b).to receive(:diamond).and_return("diamond")
    end
  end
  let(:ok) { instance_double(Process::Status, success?: true) }

  before { stub_const("#{described_class}::SOURCES", sources) }

  def cache_sources!
    FileUtils.mkdir_p(@root.join("sources"))
    sources.each { |s| File.write(@root.join("sources", s[:file]), "#{s[:id]} bytes") }
  end

  def pea_genome!
    genome = create(:genome, accession_number: described_class::ACCESSION, organism_id: 3888)
    create(:gene, genome: genome, gene_id: 127123272, chromosome_accession: "NC_066579.1",
                  start: 10, stop: 900, protein_sequence: "MKV*")
    create(:gene, genome: genome, gene_id: 127000001, protein_sequence: nil)
    genome
  end

  it "exports the pea proteins by GeneID and runs the network script on the verified inputs" do
    cache_sources!
    pea_genome!
    call = nil
    summary = { "coexpression" => { "links" => 2846 } }
    allow(Open3).to receive(:capture3) { |*args, **opts| call = [ args, opts ]; [ "#{summary.to_json}\n", "", ok ] }

    expect(builder.run!).to eq(summary)
    args, opts = call
    expect(args.first).to include("OMP_NUM_THREADS" => "4")
    expect(args).to include("--atlas", @root.join("sources/atlas.dat").to_s,
                            "--refseq-proteins", @root.join("build/refseq_proteins.fa").to_s,
                            "--diamond", "diamond", "--out-dir", @root.to_s)
    expect(opts[:chdir]).to end_with("bioservice")
    expect(File.read(@root.join("build/refseq_proteins.fa"))).to eq(">127123272 NC_066579.1:10-900\nMKV\n")
  end

  it "refuses a download whose checksum is not the pinned one and keeps nothing" do
    response = Net::HTTPOK.new("1.1", "200", "OK")
    allow(response).to receive(:read_body).and_yield("tampered")
    http = double("http")
    allow(http).to receive(:request_get).and_yield(response)
    allow(Net::HTTP).to receive(:start).and_yield(http)

    expect { builder.run! }.to raise_error(described_class::Error, /checksum \h+ is not the pinned/)
    expect(Dir.children(@root.join("sources"))).to be_empty
  end

  it "only downloads from the pinned hosts" do
    stub_const("#{described_class}::SOURCES", [ sources.first.merge(url: "https://example.org/atlas") ])
    expect { builder.run! }.to raise_error(described_class::Error, /Refusing to download from example.org/)
  end

  it "surfaces the script's error instead of leaving an empty source" do
    cache_sources!
    pea_genome!
    failed = instance_double(Process::Status, success?: false, exitstatus: 1)
    allow(Open3).to receive(:capture3).and_return([ "", "Traceback\nValueError: co-expression produced no links\n", failed ])

    expect { builder.run! }.to raise_error(described_class::Error, /exit 1.*produced no links/m)
  end
end
