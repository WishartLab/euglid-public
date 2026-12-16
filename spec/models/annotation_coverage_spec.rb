require "rails_helper"

RSpec.describe AnnotationCoverage do
  # Human GRCh38's numbers from the 2026-09-30 refresh.
  let(:stats) do
    { "coding" => 19_898, "uniprot_refseq" => 19_351, "uniprot_sequence" => 28, "uniprot_gene_protein" => 15,
      "uniprot_ncbi_link" => 5, "uniprot_gene_id" => 4, "uniprot_reviewed" => 18_853, "interpro_matched" => 19_406,
      "go_uniprot" => 18_643, "go_ncbi" => 307, "go_interpro" => 133 }
  end
  let(:sources) { { "uniprot_linked" => 39_719, "uniprot_total" => 210_788, "uniprot_release" => "2026_03" } }

  it "counts each source over the coding genes, as the refresh logs it" do
    coverage = described_class.new(stats, sources)
    expect([ coverage.uniprot, coverage.interpro, coverage.go ]).to eq([ 19_403, 19_406, 19_083 ])
    expect(coverage.line).to eq("UniProt 97.5% (18853 reviewed) · InterPro 97.5% · GO 95.9% of 19898 coding genes")
    expect(coverage.uniprot_route).to eq("identifiers")
  end

  it "names why UniProt reaches few genes" do
    coding = { "coding" => 21_404 }
    # Sorghum: a proteome from another gene set; strawberry: 101 entries in all.
    expect(described_class.new(coding, { "uniprot_linked" => 136, "uniprot_total" => 42_189 }).uniprot_route).to eq("sequence")
    expect(described_class.new(coding, { "uniprot_linked" => 0, "uniprot_total" => 101 }).uniprot_route).to eq("sparse")
    expect(described_class.new(coding, {}).uniprot_route).to be_nil
  end

  it "is nil for a genome the gene-record pass has not reached" do
    expect(described_class.for(build(:genome, annotation_refreshed_at: nil))).to be_nil
    refreshed = build(:genome, annotation_refreshed_at: Time.utc(2026, 9, 30, 17, 2),
                               annotation_sources: { "stats" => stats, "sources" => sources })
    expect(described_class.for(refreshed).as_json).to include(
      "refreshed_at" => "2026-09-30T17:02:00Z", "coding_genes" => 19_898, "uniprot" => 19_403,
      "uniprot_reviewed" => 18_853, "go_by_source" => { "uniprot" => 18_643, "ncbi" => 307, "interpro" => 133 },
      "uniprot_entries" => 210_788, "uniprot_release" => "2026_03"
    )
  end
end
