require "rails_helper"

RSpec.describe GeneXrefMerger do
  let(:genome) { create(:genome, accession_number: "GCF_000146045.2") }
  let(:other_genome) { create(:genome, accession_number: "GCF_000001405.40") }

  it "adds the report's identifiers and never overwrites what the GFF3 gave" do
    act1 = create(:gene, genome: genome, gene_id: 850_504, xrefs: { "GeneID" => "850504" })
    # A row that already names SGD keeps its own value.
    sla1 = create(:gene, genome: genome, gene_id: 852_276, xrefs: { "GeneID" => "852276", "SGD" => "S000000OWN" })

    result = described_class.new(genome, {
      "850504" => { "SGD" => "S000001855", "NCBI Ortholog" => "850504" },
      "852276" => { "SGD" => "S000002153", "Ensembl" => "ENSG00000000001" }
    }).merge!

    expect(result.to_h).to eq("genes_with_xrefs" => 2, "rows_updated" => 2)
    expect(act1.reload.xrefs).to eq("GeneID" => "850504", "SGD" => "S000001855", "NCBI Ortholog" => "850504")
    expect(sla1.reload.xrefs).to eq("GeneID" => "852276", "SGD" => "S000000OWN", "Ensembl" => "ENSG00000000001")
  end

  it "gives every row of a GeneID the same links, a pseudoautosomal gene's X and Y alike" do
    x_row = create(:gene, genome: genome, gene_id: 6_473, chromosome_accession: "NC_000023.11", xrefs: { "GeneID" => "6473" })
    y_row = create(:gene, genome: genome, gene_id: 6_473, chromosome_accession: "NC_000024.10", xrefs: nil)

    described_class.new(genome, { "6473" => { "Ensembl" => "ENSG00000185960" } }).merge!

    expect(x_row.reload.xrefs).to eq("GeneID" => "6473", "Ensembl" => "ENSG00000185960")
    expect(y_row.reload.xrefs).to eq("Ensembl" => "ENSG00000185960")
  end

  it "rewrites nothing that would not change, and nothing in another genome" do
    unchanged = create(:gene, genome: genome, gene_id: 850_504, xrefs: { "GeneID" => "850504", "SGD" => "S000001855" })
    elsewhere = create(:gene, genome: other_genome, gene_id: 850_504, xrefs: { "GeneID" => "850504" })
    stamp = 2.days.ago.change(usec: 0)
    unchanged.update_columns(updated_at: stamp)

    result = described_class.new(genome, { "850504" => { "SGD" => "S000001855" } }).merge!

    expect(result.rows_updated).to eq(0)
    expect(unchanged.reload.updated_at).to eq(stamp)
    expect(elsewhere.reload.xrefs).to eq("GeneID" => "850504")
  end

  it "ignores entries it cannot key or that carry nothing" do
    gene = create(:gene, genome: genome, gene_id: 1, xrefs: { "GeneID" => "1" })

    result = described_class.new(genome, { "not-a-gene-id" => { "SGD" => "S1" }, "1" => {}, "2" => nil }).merge!

    expect(result.to_h).to eq("genes_with_xrefs" => 0, "rows_updated" => 0)
    expect(gene.reload.xrefs).to eq("GeneID" => "1")
  end
end
