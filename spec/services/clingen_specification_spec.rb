require "rails_helper"

# The CSpec registry's own documents, MYH7's GN002 and GAA's GN010 as fetched
# 2026-11-17, in the snapshot format ClingenSpecificationFetcher writes.
module ClingenSpecificationSpecHelper
  FIXTURE = Rails.root.join("spec/fixtures/clingen_cspec/cspec-released.json")
end

# ClinGen expert panels' gene-specific rules, compiled from those documents.
RSpec.describe ClingenSpecification do
  let(:documents) { JSON.parse(ClingenSpecificationSpecHelper::FIXTURE.read).fetch("documents") }
  let(:myh7) { ClingenSpecification.compile(documents.first).first }
  let(:gaa) { ClingenSpecification.compile(documents.last).first }

  describe ".compile" do
    it "reads which strengths each criterion may take" do
      expect(myh7).to include("id" => "GN002", "gene" => "MYH7", "status" => "Released",
                              "panel" => "Cardiomyopathy Variant Curation Expert Panel")
      # Loss of function is not the mechanism: no strength of PVS1 applies.
      expect(myh7.dig("criteria", "PVS1", "strengths")).to eq([])
      expect(myh7.dig("criteria", "PM2", "strengths")).to eq(%w[supporting])
      expect(gaa.dig("criteria", "PVS1", "strengths")).to eq(%w[very_strong strong moderate])
    end

    # The registry's modified forms of "applies" ("Applicable with VCEP
    # specification", "Applicable as originally described") once read as "does
    # not", which withdrew criteria the panels use from 736 benchmark alleles.
    it "reads the modified forms of 'applicable' as applicable" do
      expect(described_class.applicable?("Applicable with VCEP specification")).to be(true)
      expect(described_class.applicable?("Applicable as originally described")).to be(true)
      expect(described_class.applicable?("Not Applicable for this VCEP")).to be(false)
      expect(described_class.applicable?("Not applicable")).to be(false)
    end

    it "reads the panel's frequency cut-offs and the measure they are stated on" do
      expect(myh7.dig("frequency", "BA1").first).to include("threshold" => 0.001, "operator" => ">=", "basis" => "faf",
                                                            "strength" => "stand_alone")
      expect(myh7.dig("frequency", "BS1").first).to include("threshold" => 0.0001, "basis" => "faf")
      expect(gaa.dig("frequency", "PM2").first).to include("threshold" => 0.001, "operator" => "<", "basis" => "af",
                                                           "strength" => "moderate", "conditions" => true)
    end

    it "leaves a cut-off on the upper bound of the 95% interval unread, since gnomAD does not publish it" do
      expect(myh7.dig("frequency", "PM2").first["unread"]).to include("upper bound")
    end
  end

  describe ClingenSpecification::Frequency do
    def read(code, text) = described_class.read(code, text)

    it "reads one cut-off however it is written" do
      expect(read("BA1", "gnomAD Grpmax FAF ≥ 1:10,000 (≥ 0.01% or 0.0001)")).to include("threshold" => 0.0001, "basis" => "faf")
      expect(read("BA1", "Grpmax Filtering AF **\\>.5%** in gnomAD")).to include("threshold" => 0.005, "operator" => ">")
      expect(read("PM2", "Frequency ≤ 1/300,000 (0.000333%) in gnomAD")["threshold"]).to be_within(1e-9).of(1.0 / 300_000)
      expect(read("BS1", "gnomAD MAF greater than or equal to 0.0005 but less than 0.001."))
        .to include("threshold" => 0.0005, "operator" => ">=", "upper" => 0.001)
    end

    it "reads BS1's band below BA1" do
      expect(read("BS1", "gnomAD Filtering allele frequency from 0.000043 (0.0043%) up to 0.00056 (0.056%)"))
        .to include("threshold" => 0.000043, "upper" => 0.00056)
      expect(read("BS1", " >0.08% to 0.2% (based on gnomAD Popmax FAF).")).to include("threshold" => 0.0008, "upper" => 0.002)
    end

    it "declines a text that states two different cut-offs, or none in the criterion's direction" do
      both = read("BA1", "Allele frequency above 0.05%. Use if variant is present at ≥0.000083 (0.0083%) in any sub-population.")
      expect(both["unread"]).to include("more than one cut-off")
      expect(read("BS1", "with ≥2,000 alleles tested")).to be_nil
    end

    it "flags conditions it does not check" do
      expect(read("BA1", "≥ 0.0015 (0.15%) in any population with ≥ 2,000 alleles tested")["conditions"]).to be(true)
      expect(read("BA1", "GnomAD filtering allele frequency ≥0.05%.")).not_to have_key("conditions")
    end
  end

  describe ".merge" do
    it "keeps only the rules every specification of a gene agrees on" do
      other = myh7.deep_dup.merge("id" => "GN999")
      other["criteria"]["PVS1"] = { "strengths" => %w[very_strong], "text" => {} }
      merged = described_class.merge([ myh7, other ])

      expect(merged["ids"]).to eq(%w[GN002 GN999])
      expect(merged["criteria"]).not_to have_key("PVS1")
      expect(merged["differing"]).to include("PVS1")
      expect(merged.dig("criteria", "PM2", "strengths")).to eq(%w[supporting])
    end
  end

  describe ClingenSpecification::Rules do
    it "withdraws, lowers, raises or keeps a criterion found by EUGLID" do
      rules = described_class.new(ClingenSpecification.merge([ gaa ]))

      expect(rules.adjust("PVS1", :very_strong)).to eq([ :keep ])
      expect(rules.adjust("PP2", :supporting).first).to eq(:withdraw)
      # GAA's panel keeps PM2 at moderate.
      expect(rules.adjust("PM2", :supporting)).to match([ :raise, :moderate, /uses PM2 at moderate/ ])

      myh7_rules = described_class.new(ClingenSpecification.merge([ myh7 ]))
      expect(myh7_rules.adjust("PVS1", :very_strong)).to match([ :withdraw, /does not use PVS1/ ])
    end
  end
end

RSpec.describe ClingenSpecificationIndex do
  it "finds a gene's specification from a symbol ANNOVAR may have joined, only when one gene has one" do
    index = described_class.new("MYH7" => { "gene" => "MYH7" }, "GAA" => { "gene" => "GAA" })

    expect(index.for("myh7")).to eq("gene" => "MYH7")
    expect(index.for("FOO;MYH7")).to eq("gene" => "MYH7")
    expect(index.for("GAA;MYH7")).to be_nil
    expect(index.for(nil)).to be_nil
  end

  it "loads what the knowledge loader stored, merged by gene" do
    sources = instance_double(ReferenceKnowledgeSources, fetch: ClingenSpecificationSpecHelper::FIXTURE.to_s)
    allow(sources).to receive(:require_file!) { |path| path }
    ReferenceKnowledgeLoader.new(sources: sources).load!(%w[clingen_cspec])

    index = described_class.load
    expect(index.size).to eq(2)
    expect(index.for("MYH7")).to include("ids" => %w[GN002])
    expect(ReferenceDataRelease.find_by(source: "clingen_cspec").version)
      .to eq("ClinGen CSpec released specifications, fetched 2026-11-17")
  end
end

RSpec.describe ClingenSpecificationFetcher do
  it "writes the released specifications whole, dated and as the current copy" do
    documents = JSON.parse(ClingenSpecificationSpecHelper::FIXTURE.read).fetch("documents")
    listing = { "data" => [
      { "@id" => "#{ClingenSpecification::REGISTRY}/api/SequenceVariantInterpretation/id/GN002", "status" => "Released" },
      { "@id" => "#{ClingenSpecification::REGISTRY}/api/SequenceVariantInterpretation/id/GN999", "status" => "Pilot Rules In Prep" }
    ] }
    http = lambda do |url|
      next listing.to_json if url == described_class::LIST

      expect(url).to include("/id/GN002?detail=high")
      { "data" => documents.first }.to_json
    end

    Dir.mktmpdir do |root|
      path = described_class.new(root: root, http: http, pause: 0).fetch!(date: "2026-11-17")
      snapshot = JSON.parse(File.read(path))

      expect(path.to_s).to eq(File.join(root, "cspec-released.json"))
      expect(File).to exist(File.join(root, "2026-11-17", "cspec-released.json"))
      expect(snapshot["specifications"]).to eq(1)
      expect(snapshot["documents"].first["@id"]).to end_with("GN002")
    end
  end
end
