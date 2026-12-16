require "rails_helper"
require "tmpdir"

RSpec.describe VcfFileDate do
  def write_vcf(dir, name, header)
    path = File.join(dir, name)
    text = "##fileformat=VCFv4.1\n#{header}#CHROM\tPOS\tID\tREF\tALT\n1\t1\t.\tA\tG\n"
    if name.end_with?(".gz")
      Zlib::GzipWriter.open(path) { |gz| gz.write(text) }
    else
      File.write(path, text)
    end
    path
  end

  it "reads ClinVar's ##fileDate from a gzipped VCF" do
    Dir.mktmpdir do |dir|
      expect(described_class.read(write_vcf(dir, "clinvar.vcf.gz", "##fileDate=2026-08-04\n"))).to eq("2026-08-04")
    end
  end

  it "accepts the undashed form dbVar writes" do
    Dir.mktmpdir do |dir|
      expect(described_class.read(write_vcf(dir, "nstd102.vcf", "##fileDate=20260616\n"))).to eq("2026-06-16")
    end
  end

  it "is nil when the header states no date" do
    Dir.mktmpdir do |dir|
      expect(described_class.read(write_vcf(dir, "plain.vcf", ""))).to be_nil
    end
  end
end
