require "rails_helper"
require Rails.root.join("db", "migrate", "20260929200100_dedupe_genes_by_locus")

# The migration removes duplicate gene rows so the unique locus index can be
# built. The test schema already has that index, so the example drops it inside
# its own transaction (Postgres rolls DDL back with everything else), seeds the
# duplicates production had, and runs `up`.
RSpec.describe DedupeGenesByLocus do
  let(:genome) { create(:genome) }

  before { allow_duplicate_gene_rows! }

  it "keeps the lowest id per locus and moves what pointed at the others" do
    kept    = create(:gene, genome: genome, gene_id: 7, chromosome_accession: "NC_1.1", transcript_accession: "NM_A.1")
    copy    = create(:gene, genome: genome, gene_id: 7, chromosome_accession: "NC_1.1", transcript_accession: "NM_B.1")
    other   = create(:gene, genome: genome, gene_id: 7, chromosome_accession: "NC_2.1", transcript_accession: "NM_C.1")
    target  = create(:gene, genome: genome, gene_id: 8, chromosome_accession: "NC_1.1")
    edge    = create(:gene_interaction, genome: genome, source_gene: copy, target_gene: target)
    atp     = Metabolite.create!(euklid_id: "EK-ATP", name: "ATP")
    link    = GeneMetabolite.create!(gene: copy, metabolite: atp)
    tx      = create(:transcript, genome: genome, gene: copy, chromosome_accession: "NC_1.1")

    described_class.new.up

    expect(Gene.where(genome: genome).pluck(:id)).to contain_exactly(kept.id, other.id, target.id)
    expect(edge.reload.source_gene_id).to eq(kept.id)
    expect(link.reload.gene_id).to eq(kept.id)
    expect(tx.reload.gene_id).to eq(kept.id)
  end

  it "leaves a genome with no duplicates untouched" do
    rows = [ create(:gene, genome: genome, gene_id: 7, chromosome_accession: "NC_1.1"),
             create(:gene, genome: genome, gene_id: 7, chromosome_accession: "NC_2.1") ]
    expect { described_class.new.up }.not_to change { Gene.where(genome: genome).pluck(:id).sort }
    expect(Gene.where(id: rows.map(&:id)).count).to eq(2)
  end
end
