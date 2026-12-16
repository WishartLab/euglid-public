require "rails_helper"

RSpec.describe RegulatoryData::YeastractAdapter do
  let(:fixture) { Rails.root.join("spec/fixtures/regulatory/yeastract_sample.tsv").to_s }
  let(:adapter) { described_class.new(tsv_paths: [ fixture ]) }

  it "skips the header row" do
    expect(adapter.each_record.to_a.size).to eq(3)
  end

  it "carries both systematic locus and standard symbol for both endpoints" do
    record = adapter.each_record.first
    expect(record.source_locus).to  eq("YGL073W")
    expect(record.source_symbol).to eq("HSF1")
    expect(record.target_locus).to  eq("YAL005C")
    expect(record.target_symbol).to eq("SSA1")
  end

  it "maps positive regulation to activates" do
    record = adapter.each_record.first
    expect(record.interaction_type).to eq("activates")
  end

  it "maps negative regulation to represses" do
    negative = adapter.each_record.to_a.last
    expect(negative.interaction_type).to eq("represses")
  end

  it "tags every record with source_db yeastract" do
    expect(adapter.each_record.map(&:source_db).uniq).to eq([ "yeastract" ])
  end

  describe "the YEASTRACT+ flat file" do
    let(:flat) { Rails.root.join("spec/fixtures/regulatory/yeastract_flat_sample.tsv").to_s }
    let(:records) { described_class.new(tsv_paths: [ flat ]).each_record.to_a.index_by { |r| [ r.source_locus, r.target_locus ] } }

    it "imports one record per pair with binding evidence, and none known only from expression" do
      expect(records.keys).to eq([ %w[YGL073W YAL005C], %w[YGL073W YNL999W], %w[YOL108C YAL005C], %w[YEL009C YCL030C] ])
    end

    it "rates binding with an expression effect by its publications, and binding alone as the low tier" do
      both = records[%w[YGL073W YAL005C]]
      expect(both).to have_attributes(source_symbol: "HSF1", target_symbol: "SSA1", confidence: "high",
                                      interaction_type: "activates", pubmed_ids: %w[111 222], source_record_id: "YGL073W|YAL005C",
                                      evidence: "YEASTRACT+ Binding: ChIP-exo; Expression: RNA-seq analysis - WT vs TF Deletion")
      expect(records[%w[YGL073W YNL999W]]).to have_attributes(confidence: "low", interaction_type: "binds", pubmed_ids: %w[111])
    end

    it "takes the sign at least 80% of three or more signed rows give" do
    expect(records[%w[YEL009C YCL030C]]).to have_attributes(interaction_type: "activates", confidence: "high")
  end

  it "leaves the effect unspecified when the pair's rows disagree, and one shared paper is medium" do
      expect(records[%w[YOL108C YAL005C]]).to have_attributes(confidence: "medium", interaction_type: "binds", pubmed_ids: %w[333])
    end

    it "reads the file gzipped, as downloaded, and keeps its low-tier records in the ingester" do
      Tempfile.create([ "yeast", ".tsv.gz" ]) do |file|
        Zlib::GzipWriter.open(file.path) { |gz| gz.write(File.read(flat)) }
        expect(described_class.new(tsv_paths: [ file.path ]).each_record.count).to eq(4)
      end
      expect(described_class.new(tsv_paths: []).keeps_low_confidence?).to be(true)
    end
  end
end
