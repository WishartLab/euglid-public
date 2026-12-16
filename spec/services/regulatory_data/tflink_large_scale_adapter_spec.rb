require "rails_helper"

RSpec.describe RegulatoryData::TflinkLargeScaleAdapter do
  let(:fixture) { Rails.root.join("spec/fixtures/regulatory/tflink_ls_sample.tsv").to_s }
  let(:records) { described_class.new(tsv_paths: [ fixture ]).each_record.to_a }

  it "keeps only pairs with no small-scale evidence, which the small-scale file holds" do
    expect(records.map { |r| [ r.source_symbol, r.target_symbol ] }).to eq([ %w[sox2 agk], %w[sox2 slc25a46] ])
  end

  it "files every binding record as low tier under its own source, however many studies or databases it cites" do
    expect(records.map(&:confidence).uniq).to eq([ "low" ])
    expect(records.map(&:source_db).uniq).to eq([ "tflink_ls" ])
    expect(records.map(&:interaction_type).uniq).to eq([ "binds" ])
    expect(records.last.pubmed_ids).to eq(%w[27924024 29140464])
    expect(records.first.evidence).to eq("chromatin immunoprecipitation assay / GTRD")
  end

  it "reads NCBI gene IDs, and asks the ingester to keep its low-tier records" do
    expect([ records.first.source_ncbi_id, records.first.target_ncbi_id ]).to eq([ 30122, 393728 ])
    expect(described_class.new(tsv_paths: []).keeps_low_confidence?).to be(true)
    expect(RegulatoryData::TflinkAdapter.new(tsv_paths: []).keeps_low_confidence?).to be(false)
  end
end
