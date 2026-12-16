require "rails_helper"
require "zlib"

RSpec.describe RegulatoryData::GtrdAdapter do
  it "reads one factor's file as low-tier binding to genes named by locus tag, the factor by its Gene ID" do
    Dir.mktmpdir do |dir|
      File.write(File.join(dir, "Q9LUH3.txt"), "ID\tGene symbol\tSiteCount\nAT1G01080\t\t1\nAT1G01100\tRPP1A\t3\n")
      File.write(File.join(dir, "P99999.txt"), "ID\tGene symbol\tSiteCount\nAT1G01110\tIQD18\t1\n")
      Zlib::GzipWriter.open(File.join(dir, "map.tab.gz")) { |gz| gz.write("Q9LUH3\tQ9LUH3_ARATH\t839226\tNP_1\n") }
      records = described_class.new(tsv_paths: Dir[File.join(dir, "*.txt")].sort, idmapping_path: File.join(dir, "map.tab.gz")).each_record.to_a

      by_target = records.index_by(&:target_locus)
      expect(by_target["AT1G01100"]).to have_attributes(source_ncbi_id: 839226, source_uniprot: nil, target_symbol: nil,
                                                        interaction_type: "binds", confidence: "low", source_db: "gtrd",
                                                        evidence: "GTRD ChIP-seq meta-clusters in the promoter (-1000/+100): 3",
                                                        source_record_id: "Q9LUH3|AT1G01100")
      expect(by_target["AT1G01110"]).to have_attributes(source_ncbi_id: nil, source_uniprot: "P99999")
      expect(described_class.new(tsv_paths: []).keeps_low_confidence?).to be(true)
    end
  end

  it "puts the organism's locus-tag prefix before GTRD's gene ID" do
    Dir.mktmpdir do |dir|
      File.write(File.join(dir, "Q10000.txt"), "ID\tGene symbol\tSiteCount\nSPAC3A11.12c\trpt5\t1\n")
      record = described_class.new(tsv_paths: [ File.join(dir, "Q10000.txt") ], locus_prefix: "SPOM_").each_record.first
      expect(record).to have_attributes(target_locus: "SPOM_SPAC3A11.12c", source_record_id: "Q10000|SPAC3A11.12c")
    end
  end
end
