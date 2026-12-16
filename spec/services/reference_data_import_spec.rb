require "rails_helper"
require "tmpdir"

RSpec.describe "Reference import provenance" do
  around do |example|
    Dir.mktmpdir do |root|
      @path = File.join(root, "mondo/releases/v2026-08-04/mondo.obo")
      FileUtils.mkdir_p(File.dirname(@path))
      File.write(@path, <<~OBO)
        format-version: 1.2
        data-version: releases/2026-08-04

        [Term]
        id: MONDO:0009061
        name: cystic fibrosis
        xref: OMIM:219700 {source="MONDO:equivalentTo"}
        property_value: skos:exactMatch OMIM:219700
      OBO
      @sources = ReferenceKnowledgeSources.new(knowledge_root: root)
      @loader = ReferenceKnowledgeLoader.new(sources: @sources)
      example.run
    end
  end

  it "records the source checksum and explicit version and retains mapping qualifiers" do
    expect(@loader.load!([ "mondo" ])).to eq("mondo" => 1)
    receipt = ReferenceDataRelease.find_by!(source: "mondo")
    expect(receipt).to have_attributes(version: "releases/2026-08-04", sha256: Digest::SHA256.file(@path).hexdigest, record_count: 1)
    term = ReferenceTerm.find_by!(term_id: "MONDO:0009061")
    expect(term.xrefs).to eq([ "OMIM:219700" ])
    expect(term.payload["xref_assertions"]).to eq([ 'OMIM:219700 {source="MONDO:equivalentTo"}' ])
  end

  it "rolls back both records and receipt when a replacement fails" do
    @loader.load!([ "mondo" ])
    original = ReferenceDataRelease.find_by!(source: "mondo").attributes
    File.write(@path, File.read(@path).sub("cystic fibrosis", "changed name"))
    allow_any_instance_of(ReferenceDataRelease).to receive(:update!).and_raise(ActiveRecord::RecordInvalid)
    expect { @loader.load!([ "mondo" ]) }.to raise_error(ActiveRecord::RecordInvalid)
    expect(ReferenceTerm.find_by!(term_id: "MONDO:0009061").name).to eq("cystic fibrosis")
    expect(ReferenceDataRelease.find_by!(source: "mondo").attributes).to eq(original)
  end

  it "leaves unknown upstream versions unknown" do
    File.write(@path, File.read(@path).sub("data-version: releases/2026-08-04\n", ""))
    @loader.load!([ "mondo" ])
    expect(ReferenceDataRelease.find_by!(source: "mondo").version).to be_nil
  end
  it "reads the creation date ClinGen writes as its CSV's second row" do
    path = File.join(File.dirname(@path), "../../../clingen/2026-08-05/clingen_dosage_genes_and_regions.csv")
    FileUtils.mkdir_p(File.dirname(path))
    File.write(path, <<~CSV)
      "CLINGEN DOSAGE SENSITIVITY CURATIONS","",""
      "FILE CREATED: 2026-08-05","",""
      "GENE SYMBOL","HGNC ID","HAPLOINSUFFICIENCY"
    CSV

    expect(@loader.send(:source_version, path)).to eq("2026-08-05")
  end

  it "reads gnomAD's release from the directory gnomAD publishes it under" do
    path = File.join(File.dirname(@path), "gnomAD/source/GRCh38/v4.1.1/constraint/metrics.tsv")
    FileUtils.mkdir_p(File.dirname(path))
    File.write(path, "gene\ttranscript\n")

    expect(@loader.send(:source_version, path)).to eq("v4.1.1")
  end
end
