require "rails_helper"

# The sample inputs beside each submission form (config/sample_inputs.yml).
RSpec.describe SampleInputs do
  let(:dir) { Pathname(Dir.mktmpdir) }
  let(:config) { dir.join("sample_inputs.yml") }
  let(:bytes) { "ACGT" * 10 }
  let(:examples) { dir.join("examples").tap(&:mkpath) }

  after { FileUtils.remove_entry(dir) }

  def write_config(size: bytes.bytesize, sha256: Digest::SHA256.hexdigest(bytes))
    config.write({
      "fasta" => { "file" => "yeast.zip", "bytes" => size, "sha256" => sha256, "title" => "Yeast", "minutes" => 3 },
      "human_vcf" => { "file" => "trio.vcf.gz", "bytes" => 10, "sha256" => "0" * 64, "title" => "Trio",
                       "samples" => { "NA12878" => { "role" => "proband" } } },
      "unknown" => { "file" => "x", "bytes" => 1, "sha256" => "0" }
    }.to_yaml)
  end

  def samples = described_class.new(config: config, directory: examples)

  it "offers a sample whose file is present at its size, without its checksum" do
    write_config
    examples.join("yeast.zip").write(bytes)

    expect(samples.for_browser).to eq(
      "fasta" => { "title" => "Yeast", "minutes" => 3, "file" => "yeast.zip", "bytes" => 40, "url" => "/examples/yeast.zip" }
    )
  end

  it "gives the tutorials each kind's minutes from the config, present file or not" do
    write_config

    expect(samples.minutes("fasta")).to eq(3)
    expect(samples.minutes(:human_vcf)).to be_nil
    expect(samples.minutes("unknown")).to be_nil
  end

  it "hides a sample whose file is missing or half copied" do
    write_config
    examples.join("yeast.zip").write(bytes[0, 10])

    expect(samples.for_browser).to eq({})
  end

  it "gives each page only the kinds it asks for" do
    write_config
    examples.join("yeast.zip").write(bytes)
    examples.join("trio.vcf.gz").write("0123456789")

    expect(samples.for_browser(%w[human_vcf]).keys).to eq(%w[human_vcf])
    expect(samples.for_browser(%w[human_vcf])["human_vcf"]["samples"]).to eq("NA12878" => { "role" => "proband" })
  end

  it "verifies size and checksum, naming what is wrong" do
    write_config(sha256: "f" * 64)
    examples.join("yeast.zip").write(bytes)

    expect(samples.verify).to contain_exactly(
      a_hash_including(kind: "fasta", ok: false, problem: "sha256 differs from config/sample_inputs.yml"),
      a_hash_including(kind: "human_vcf", ok: false, problem: start_with("missing"))
    )
  end

  it "offers nothing when the config is absent" do
    expect(samples.for_browser).to eq({})
  end

  it "keeps the configured samples consistent with the forms that load them" do
    real = described_class.new.entries.to_h { |entry| [ entry.kind, entry.settings ] }

    expect(real.keys).to match_array(described_class::KINDS)
    real.each_value do |settings|
      expect(settings).to include("file", "bytes", "sha256", "title", "description", "source", "source_url", "minutes")
      expect(settings["minutes"]).to be_a(Integer)
      expect(settings["sha256"]).to match(/\A\h{64}\z/)
    end
    expect(real.dig("human_vcf", "samples").values.pluck("role")).to match_array(%w[proband father mother])
    expect(real.dig("human_vcf", "samples").values.pluck("role")).to all(be_in(Sample::PEDIGREE_ROLES))
    expect(real.dig("human_vcf", "phenotype_terms").pluck("term_id")).to all(match(/\AHP:\d{7}\z/))
    expect(real.dig("eukaryote_vcf", "reference_accession")).to match(/\AGC[AF]_\d{9}\.\d+\z/)
  end
end
