require "rails_helper"
require "zlib"

RSpec.describe RegulatoryData::CollectriAdapter do
  def records(name)
    described_class.new(tsv_paths: [ Rails.root.join("spec/fixtures/regulatory/#{name}").to_s ])
                   .each_record.to_a.index_by { |r| [ r.source_symbol, r.target_symbol ] }
  end

  let(:human) { records("collectri_human_sample.tsv") }

  it "keeps a literature sign and only CollecTRI's own citations" do
    expect(human[%w[TP53 CDKN1A]]).to have_attributes(interaction_type: "activates", confidence: "high",
                                                      pubmed_ids: %w[111 222], source_db: "collectri",
                                                      evidence: "CollecTRI; sign from the literature")
  end

  it "credits a complex to each member, and an unsigned duplicate does not cancel the sign" do
    expect(human[%w[FOS MMP1]]).to have_attributes(interaction_type: "activates", pubmed_ids: %w[444], confidence: "medium")
    jun = human[%w[JUN MMP1]]
    expect(jun).to have_attributes(interaction_type: "activates", pubmed_ids: %w[444 555], confidence: "high")
    expect(jun.evidence).to include("as part of the JUN–FOS complex")
  end

  it "leaves default-activation, regulon and conflicting pairs unspecified" do
    expect(human[%w[MYC TERT]]).to have_attributes(interaction_type: "binds")
    expect(human[%w[MYC TERT]].evidence).to include("sign not established (default activation)")
    expect(human[%w[E2F1 CCNE1]]).to have_attributes(interaction_type: "binds")
    expect(human[%w[E2F1 CCNE1]].evidence).to include("sources disagree")
    expect(human[%w[SP1 GAPDH]]).to have_attributes(interaction_type: "binds", confidence: "low")
  end

  it "names genes by NCBI Gene ID through UniProt's ID mapping, dropping a symbol that only repeats the accession" do
    Dir.mktmpdir do |dir|
      header = File.readlines(Rails.root.join("spec/fixtures/regulatory/collectri_mouse_sample.tsv")).first
      File.write(File.join(dir, "rat.tsv"), header +
        "A0A8I5ZJK5\tP04640\tA0A8I5ZJK5\tBglap\tTrue\tTrue\tFalse\tTrue\tTrue\tFalse\tCollecTRI\tCollecTRI:1\t" \
        "{\"CollecTRI_sign_decision\": \"PMID\"}\t10116\t10116\n")
      Zlib::GzipWriter.open(File.join(dir, "rat.idmapping.tab.gz")) do |gz|
        gz.write("A0A8I5ZJK5\tA0A8I5ZJK5_RAT\t689519\tXP_1\nP04640\tOSTCN_RAT\t25295; 999\tNP_1\n")
      end
      rec = described_class.new(tsv_paths: [ File.join(dir, "rat.tsv") ]).each_record.to_a.sole
      expect(rec).to have_attributes(source_symbol: nil, source_ncbi_id: 689519, source_uniprot: "A0A8I5ZJK5",
                                     target_symbol: "Bglap", target_ncbi_id: nil, target_uniprot: "P04640")
    end
  end

  it "imports only literature-signed pairs carried to mouse by orthology, as inferred" do
    mouse = records("collectri_mouse_sample.tsv")
    expect(mouse.keys).to eq([ %w[Trp53 Cdkn1a] ])
    expect(mouse[%w[Trp53 Cdkn1a]]).to have_attributes(interaction_type: "represses", confidence: "inferred",
                                                       source_db: "collectri_ortholog", pubmed_ids: %w[888])
    expect(mouse[%w[Trp53 Cdkn1a]].evidence).to start_with("CollecTRI human network, carried across by orthology")
  end
end
