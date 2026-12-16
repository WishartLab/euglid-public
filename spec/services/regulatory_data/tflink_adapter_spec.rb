require "rails_helper"

RSpec.describe RegulatoryData::TflinkAdapter do
  let(:fixture) { Rails.root.join("spec/fixtures/regulatory/tflink_sample.tsv").to_s }
  let(:adapter) { described_class.new(tsv_paths: [ fixture ]) }

  it "yields a record per parseable row" do
    records = adapter.each_record.to_a
    expect(records.size).to eq(2)
  end

  it "skips rows with a dash placeholder in either symbol" do
    records = adapter.each_record.to_a
    symbols = records.map(&:source_symbol)
    expect(symbols).not_to include("ESR1")
  end

  it "extracts NCBI gene IDs when present" do
    record = adapter.each_record.first
    expect(record.source_ncbi_id).to eq(7157)
    expect(record.target_ncbi_id).to eq(1026)
  end

  it "splits PubMed IDs on semicolons" do
    record = adapter.each_record.first
    expect(record.pubmed_ids).to eq(%w[8242752 9192633])
  end

  it "does not infer regulatory effect from assay names" do
    types = adapter.each_record.map(&:interaction_type)
    expect(types.uniq).to eq([ "binds" ])
  end

  it "assigns high confidence when multi-PMID and multi-source" do
    record = adapter.each_record.first
    expect(record.confidence).to eq("high")
  end

  it "tags every record with source_db tflink" do
    expect(adapter.each_record.map(&:source_db).uniq).to eq([ "tflink" ])
  end
  it "reads the official NCBI.GeneID column names" do
    Tempfile.create([ "tflink", ".tsv" ]) do |file|
      file.write(File.read(fixture).gsub("GeneID.", "NCBI.GeneID."))
      file.flush
      row = described_class.new(tsv_paths: [ file.path ]).each_record.first
      expect(row.source_ncbi_id).to eq(7157)
      expect(row.target_ncbi_id).to eq(1026)
    end
  end
end
