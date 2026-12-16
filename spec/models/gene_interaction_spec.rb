require "rails_helper"

RSpec.describe GeneInteraction, type: :model do
  let(:genome) { create(:genome) }
  let(:src)    { create(:gene, genome: genome) }
  let(:tgt)    { create(:gene, genome: genome) }

  it "creates a valid edge" do
    edge = build(:gene_interaction, genome: genome, source_gene: src, target_gene: tgt)
    expect(edge).to be_valid
  end

  it "rejects self-loops" do
    edge = build(:gene_interaction, genome: genome, source_gene: src, target_gene: src)
    expect(edge).not_to be_valid
    expect(edge.errors[:target_gene_id]).to be_present
  end

  it "requires genome to match both endpoints' genome" do
    other = create(:genome, accession_number: "GCF_OTHER.1")
    foreign_target = create(:gene, genome: other)
    edge = build(:gene_interaction, genome: genome, source_gene: src, target_gene: foreign_target)
    expect(edge).not_to be_valid
    expect(edge.errors[:genome_id]).to be_present
  end

  it "enforces unique (source_gene_id, target_gene_id, source_db) — one edge per source DB" do
    create(:gene_interaction, genome: genome, source_gene: src, target_gene: tgt,
                              source_db: "trrust", source_record_id: "a")
    dup = build(:gene_interaction,  genome: genome, source_gene: src, target_gene: tgt,
                                    source_db: "trrust", source_record_id: "b")
    expect(dup).not_to be_valid
    expect(dup.errors[:source_gene_id]).to be_present
  end

  it "allows the same TF→target edge from different source DBs" do
    create(:gene_interaction, genome: genome, source_gene: src, target_gene: tgt,
                              source_db: "trrust", source_record_id: "a")
    other_db = build(:gene_interaction, genome: genome, source_gene: src, target_gene: tgt,
                                        source_db: "tflink", source_record_id: "b")
    expect(other_db).to be_valid
  end

  it "rejects unknown source_db values" do
    edge = build(:gene_interaction, genome: genome, source_gene: src, target_gene: tgt, source_db: "bogus")
    expect(edge).not_to be_valid
  end

  describe "associations" do
    it "exposes outgoing/incoming regulations on Gene" do
      create(:gene_interaction, genome: genome, source_gene: src, target_gene: tgt)
      expect(src.outgoing_regulations.count).to eq(1)
      expect(tgt.incoming_regulations.count).to eq(1)
    end
  end

  describe ".curated scope" do
    it "excludes low confidence" do
      create(:gene_interaction, genome: genome, source_gene: src, target_gene: tgt,
                                confidence: "high", source_record_id: "rA")
      create(:gene_interaction, genome: genome, source_gene: src, target_gene: tgt,
                                confidence: "low",  source_record_id: "rB", source_db: "tflink")
      expect(described_class.curated.count).to eq(1)
    end
  end
end
