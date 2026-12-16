require "rails_helper"
require "tmpdir"

RSpec.describe RegulatoryData::PeaAtlasAdapter do
  let(:fixture) { Rails.root.join("spec/fixtures/regulatory/pea_atlas_sample.tsv").to_s }
  let(:records) { described_class.new(tsv_paths: [ fixture ]).each_record.to_a }

  it "reads one record per row, skipping blank lines" do
    expect(records.size).to eq(2)
  end

  it "resolves by NCBI GeneID only, as an unspecified effect on the inferred tier" do
    record = records.first
    expect(record).to have_attributes(source_ncbi_id: 127123272, target_ncbi_id: 127128740,
                                      source_symbol: nil, target_symbol: nil,
                                      interaction_type: "binds", confidence: "inferred",
                                      pubmed_ids: [], source_db: "pea_atlas",
                                      source_record_id: "Psat1g083200|Psat3g204880")
  end

  it "keeps the co-expression scores and the v1a identifiers in the evidence text" do
    expect(records.last.evidence).to include("mutual rank 1.0 (1.41 with each study centred)",
                                             "Pearson r 0.791 (0.825)", "MIKC_MADS factor",
                                             "Psat1g126560 → Psat4g046280")
  end

  it "fails on a file without the expected columns or a row without GeneIDs" do
    Dir.mktmpdir do |dir|
      header_only = File.join(dir, "bad_header.tsv")
      File.write(header_only, "tf_gene_id\ttarget_gene_id\n1\t2\n")
      expect { described_class.new(tsv_paths: [ header_only ]).each_record.to_a }
        .to raise_error(/missing columns tf_v1a/)

      no_id = File.join(dir, "no_id.tsv")
      File.write(no_id, File.readlines(fixture).first + "\t127128740\tPsat1g1\tPsat3g2\tLBD\t1\t1\t0.9\t0.9\n")
      expect { described_class.new(tsv_paths: [ no_id ]).each_record.to_a }.to raise_error(/without NCBI GeneIDs/)
    end
  end
end
