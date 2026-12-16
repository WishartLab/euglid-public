require "rails_helper"
require "tmpdir"

# X2's truth set: ClinGen expert-panel curations as a GRCh38 VCF. Every HGVS form
# the export uses is converted against the FASTA, not trusted.
RSpec.describe ClingenTruthSet do
  HEADER = [ "#Variation", "ClinVar Variation Id", "Allele Registry Id", "HGVS Expressions", "HGNC Gene Symbol",
             "Disease", "Mondo Id", "Mode of Inheritance", "Assertion", "Applied Evidence Codes (Met)",
             "Applied Evidence Codes (Not Met)", "Summary of interpretation", "PubMed Articles", "Expert Panel",
             "Guideline", "Approval Date", "Published Date", "Retracted", "Evidence Repo Link", "Uuid" ].freeze

  def row(caid, hgvs, assertion, met, not_met = "", retracted: "false")
    values = { "Allele Registry Id" => caid, "HGVS Expressions" => hgvs, "Assertion" => assertion,
               "Applied Evidence Codes (Met)" => met, "Applied Evidence Codes (Not Met)" => not_met,
               "Retracted" => retracted, "Expert Panel" => "Test VCEP", "HGNC Gene Symbol" => "GENE" }
    HEADER.map { |name| values.fetch(name.delete_prefix("#"), "") }.join("\t")
  end

  it "converts each change form against the FASTA and keeps the curation's codes" do
    Dir.mktmpdir do |dir|
      fasta = File.join(dir, "ref.fa")
      # chr17 positions 1-20: ACGTACGTAC GTACGTACGT
      File.write(fasta, ">chr17\nACGTACGTACGTACGTACGT\n")
      File.write("#{fasta}.fai", "chr17\t20\t7\t20\t21\n")
      tsv = File.join(dir, "erepo.tsv")
      File.write(tsv, ([ HEADER.join("\t") ] + [
        row("CA1", "NM_1:c.1A>G, NC_000017.11:g.2C>T", "Pathogenic", "PVS1, PM2_Supporting, PP4_Moderate", "PS1"),
        row("CA2", "NC_000017.11:g.5_6del", "Likely Pathogenic", "PVS1_Strong"),
        row("CA3", "NC_000017.11:g.9dup", "Likely Benign", "BS1, BP4"),
        row("CA4", "NC_000017.11:g.10_11insTT", "Uncertain Significance", "PM2"),
        row("CA5", "NC_000017.11:g.12_13delinsA", "Benign", "BA1"),
        row("CA6", "NC_000017.11:g.3A>T", "Benign", "BA1"),
        row("CA7", "NC_000017.10:g.3G>T", "Benign", "BA1"),
        row("CA8", "NC_000017.11:g.4T>A", "Benign", "BA1", retracted: "true"),
        row("CA1", "NC_000017.11:g.2C>T", "Likely Pathogenic", "PVS1")
      ]).join("\n") + "\n")

      result = described_class.new(fasta).build(tsv, File.join(dir, "truth.vcf"), File.join(dir, "curations.jsonl"))

      records = File.readlines(File.join(dir, "truth.vcf")).reject { |l| l.start_with?("#") }.map { |l| l.split("\t").first(5) + [ l.split("\t")[7] ] }
      expect(records).to eq([
        %w[chr17 2 . C T CAID=CA1],
        %w[chr17 4 . TAC T CAID=CA2],
        %w[chr17 8 . T TA CAID=CA3],
        %w[chr17 10 . C CTT CAID=CA4],
        %w[chr17 12 . TA A CAID=CA5]
      ])
      expect(result.records).to eq(5)
      expect(result.curations).to eq(6)
      expect(result.skipped).to include("reference base differs" => 1, "no GRCh38 genomic HGVS" => 1, "retracted" => 1)
      first = JSON.parse(File.readlines(File.join(dir, "curations.jsonl")).first)
      expect(first).to include("caid" => "CA1", "assertion" => "pathogenic",
                               "met" => [ %w[PVS1 very_strong], %w[PM2 supporting], %w[PP4 moderate] ],
                               "not_met" => [ %w[PS1 strong] ])
    end
  end

  it "reads ClinGen's strength suffixes" do
    expect(described_class.parse_code("PS2_VeryStrong")).to eq(%w[PS2 very_strong])
    expect(described_class.parse_code("BS1_Supporting")).to eq(%w[BS1 supporting])
    expect(described_class.parse_code("BA1")).to eq(%w[BA1 very_strong])
    expect(described_class.parse_code("not a code")).to be_nil
  end
end
