require "rails_helper"

RSpec.describe RegulatoryData::TrrustAdapter do
  let(:fixture) { Rails.root.join("spec/fixtures/regulatory/trrust_sample.tsv").to_s }
  let(:adapter) { described_class.new(tsv_paths: [ fixture ]) }

  it "parses all four rows" do
    expect(adapter.each_record.to_a.size).to eq(4)
  end

  it "maps mode strings to interaction_type" do
    types = adapter.each_record.map { |r| [ r.source_symbol, r.target_symbol, r.interaction_type ] }
    expect(types).to include([ "TP53", "CDKN1A", "activates" ])
    expect(types).to include([ "MYC",  "CDKN1A", "represses" ])
    expect(types).to include([ "TP53", "TP53",   "binds" ])
  end

  it "marks rows with multiple PMIDs as high confidence" do
    multi = adapter.each_record.find { |r| r.target_symbol == "CDKN1A" && r.source_symbol == "TP53" }
    expect(multi.confidence).to eq("high")
  end

  it "marks single-PMID rows as medium confidence" do
    single = adapter.each_record.find { |r| r.target_symbol == "BAX" }
    expect(single.confidence).to eq("medium")
  end

  it "tags every record with source_db trrust" do
    expect(adapter.each_record.map(&:source_db).uniq).to eq([ "trrust" ])
  end
end
