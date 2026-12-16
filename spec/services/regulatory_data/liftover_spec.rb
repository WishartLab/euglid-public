require "rails_helper"

RSpec.describe RegulatoryData::Liftover do
  around { |example| Dir.mktmpdir { |dir| @dir = Pathname(dir); example.run } }

  let(:source) { @dir.join("mouse.gff3").tap { |p| p.write("chr1\tTFLink\tsite\t10\t20\t.\t+\t.\tID=a\n") } }
  let(:chain) { @dir.join("mouse.chain.gz").tap { |p| p.write("chain") } }
  let(:dest) { @dir.join("mouse.lifted.gff3") }
  let(:ok) { instance_double(Process::Status, success?: true) }

  it "runs CrossMap gff with the chain and keeps a complete output only" do
    expect(Open3).to receive(:capture3).with("CrossMap", "gff", chain.to_s, source.to_s, "#{dest}.part") do |*args|
      File.write(args.last, "lifted")
      [ "", "", ok ]
    end
    expect(described_class.gff(source, chain, dest)).to eq(dest)
    expect(dest.read).to eq("lifted")
    expect(Pathname("#{dest}.part")).not_to exist
  end

  it "reuses an output newer than its inputs" do
    dest.write("old")
    FileUtils.touch(dest, mtime: Time.now + 60)
    expect(Open3).not_to receive(:capture3)
    expect(described_class.gff(source, chain, dest).read).to eq("old")
  end

  it "says plainly when CrossMap fails, and leaves no output" do
    allow(Open3).to receive(:capture3).and_return([ "", "chain format error\n", instance_double(Process::Status, success?: false) ])
    expect { described_class.gff(source, chain, dest) }.to raise_error(/CrossMap failed .*chain format error/)
    expect(dest).not_to exist
  end
end
