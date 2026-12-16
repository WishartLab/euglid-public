require "rails_helper"
require "tmpdir"

RSpec.describe GeneRecordIngester do
  let(:genome) { create(:genome, accession_number: "GCF_000146045.2") }
  let!(:chr_ii) { create(:chromosome, genome: genome, chr_accession: "NC_001134.8", name: "II") }
  let(:sla1_id) { 852_276 }
  let(:trna_id) { 852_166 }

  around do |example|
    Dir.mktmpdir { |dir| @dir = dir; example.run }
  end

  def ingest(records)
    described_class.new(genome, write_gene_records(@dir, records)).ingest!
  end

  it "writes one row per locus with every column from the record" do
    path = write_gene_records(@dir, gene_record_fixture)
    result = described_class.new(genome, path).ingest!

    expect(result.to_h).to include(upserted: 2, inserted: 2, retired: 0, skipped_no_chromosome: 0)
    expect(File.exist?(path)).to be(false)

    sla1 = genome.genes.find_by(gene_id: sla1_id)
    expect(sla1).to have_attributes(
      chromosome_accession: "NC_001134.8", chromosome_id: chr_ii.id, genome_accession: "GCF_000146045.2",
      transcript_accession: "NM_001178247.1", protein_accession: "NP_009546.1",
      uniprot_accession: "P32790", uniprot_reviewed: true, uniprot_match: "refseq", uniprot_isoform: "P32790",
      biotype_family: "PROTEIN_CODING", xrefs: { "GeneID" => "852276" }
    )
    expect(sla1.protein_sequence.length).to eq(1244)
    expect(sla1.domains.first).to include("name" => "SH3 1", "start" => 3, "end" => 68, "source" => "UniProt")
    expect(sla1.go_biological_processes.first).to include("evidence_code" => "IMP", "assigned_by" => "SGD")
    # Composition ratios are filled in SQL once the protein is stored.
    expect(sla1.cysteine_content).to be_present

    trna = genome.genes.find_by(gene_id: trna_id)
    expect(trna).to have_attributes(biotype: "tRNA", protein_accession: nil, uniprot_accession: nil)
  end

  it "keeps the first of two records for one locus instead of failing the upsert" do
    # Human GRCh38 held one: GeneID 124905152, a pseudogene in two GFF parts on
    # chr22. Both in one batch made ON CONFLICT affect a row twice.
    first = gene_record(symbol: "PART1", start: 100, stop: 900)
    second = gene_record(symbol: "PART2", start: 400, stop: 500)
    result = ingest([ first, second ])

    expect(result.to_h).to include(upserted: 1, skipped_duplicate_locus: 1)
    expect(genome.genes.where(gene_id: sla1_id).pluck(:symbol)).to eq([ "PART1" ])
  end

  it "rebuilds the gene set: stale rows are retired and what pointed at them moves" do
    # The product-report build's rows: SLA1 on another isoform (same locus, so
    # updated in place), a copy of SLA1 on a contig this genome does not hold,
    # and a gene the annotation no longer has.
    product_row = create(:gene, genome: genome, gene_id: sla1_id, chromosome_accession: "NC_001134.8",
                                transcript_accession: "NM_OLD.1", uniprot_accession: nil)
    foreign_copy = create(:gene, genome: genome, gene_id: sla1_id, chromosome_accession: "NC_060925.1",
                                 transcript_accession: "NM_OTHER.1")
    vanished = create(:gene, genome: genome, gene_id: 999_999, chromosome_accession: "NC_001134.8",
                             transcript_accession: "NM_GONE.1")
    trna_row = create(:gene, genome: genome, gene_id: trna_id, chromosome_accession: "NC_001134.8",
                             transcript_accession: nil)

    moved = create(:gene_interaction, genome: genome, source_gene: foreign_copy, target_gene: trna_row)
    gone  = create(:gene_interaction, genome: genome, source_gene: vanished, target_gene: trna_row)
    atp = Metabolite.create!(euklid_id: "EK-ATP", name: "ATP")
    moved_link = GeneMetabolite.create!(gene: foreign_copy, metabolite: atp, rhea_id: "RHEA:10596")
    gone_link  = GeneMetabolite.create!(gene: vanished, metabolite: atp)

    result = ingest(gene_record_fixture)

    expect(result.to_h).to include(upserted: 2, inserted: 0, retired: 2, repointed_to_replacement: 1)
    expect(genome.genes.pluck(:id)).to contain_exactly(product_row.id, trna_row.id)
    expect(product_row.reload.transcript_accession).to eq("NM_001178247.1")
    expect(product_row.uniprot_accession).to eq("P32790")

    expect(moved.reload.source_gene_id).to eq(product_row.id)
    expect(GeneInteraction.exists?(gone.id)).to be(false)
    expect(moved_link.reload.gene_id).to eq(product_row.id)
    expect(GeneMetabolite.exists?(gone_link.id)).to be(false)
  end

  it "keeps both loci of a pseudoautosomal gene, which share a transcript accession" do
    create(:chromosome, genome: genome, chr_accession: "NC_001133.9", name: "I")
    ingest([ gene_record, gene_record(chromosome_accession: "NC_001133.9") ])

    rows = genome.genes.where(gene_id: sla1_id)
    expect(rows.pluck(:chromosome_accession)).to contain_exactly("NC_001134.8", "NC_001133.9")
    expect(rows.pluck(:transcript_accession).uniq).to eq([ "NM_001178247.1" ])
  end

  it "does not store a record on a contig the genome does not hold" do
    result = ingest([ gene_record(chromosome_accession: "NC_MISSING.1") ])
    expect(result.skipped_no_chromosome).to eq(1)
    expect(genome.genes.count).to eq(0)
  end

  it "changes nothing on a second run of the same records" do
    ingest(gene_record_fixture)
    ids = genome.genes.order(:id).pluck(:id)

    result = ingest(gene_record_fixture)

    expect(result.to_h).to include(inserted: 0, retired: 0)
    expect(genome.genes.order(:id).pluck(:id)).to eq(ids)
  end

  it "leaves another genome's rows alone" do
    other = create(:gene, gene_id: sla1_id, chromosome_accession: "NC_001134.8")
    ingest(gene_record_fixture)
    expect(Gene.exists?(other.id)).to be(true)
  end
end

RSpec.describe GeneRowRetirement do
  let(:genome) { create(:genome) }
  let(:keep)   { create(:gene, genome: genome, gene_id: 1) }
  let(:stale_a) { create(:gene, genome: genome, gene_id: 1) }
  let(:stale_b) { create(:gene, genome: genome, gene_id: 1) }
  let(:target) { create(:gene, genome: genome, gene_id: 2) }

  it "keeps one edge when several merged rows had the same one, preferring the kept row's own" do
    own = create(:gene_interaction, genome: genome, source_gene: keep, target_gene: target)
    create(:gene_interaction, genome: genome, source_gene: stale_a, target_gene: target)
    create(:gene_interaction, genome: genome, source_gene: stale_b, target_gene: target)

    result = described_class.retire!(stale_a.id => keep.id, stale_b.id => keep.id)

    expect(GeneInteraction.where(target_gene: target).pluck(:id)).to eq([ own.id ])
    expect(result.to_h).to include(deleted: 2, interactions_dropped: 2)
  end

  it "moves one of two identical edges when the kept row had none" do
    first = create(:gene_interaction, genome: genome, source_gene: stale_a, target_gene: target)
    create(:gene_interaction, genome: genome, source_gene: stale_b, target_gene: target)

    described_class.retire!(stale_a.id => keep.id, stale_b.id => keep.id)

    expect(GeneInteraction.where(target_gene: target).pluck(:id, :source_gene_id)).to eq([ [ first.id, keep.id ] ])
  end

  it "drops an edge that would join the kept row to itself" do
    create(:gene_interaction, genome: genome, source_gene: stale_a, target_gene: keep)
    described_class.retire!(stale_a.id => keep.id)
    expect(GeneInteraction.where(genome: genome)).to be_empty
  end

  it "keeps one link per gene and metabolite" do
    atp = Metabolite.create!(euklid_id: "EK-ATP", name: "ATP")
    GeneMetabolite.create!(gene: keep, metabolite: atp)
    GeneMetabolite.create!(gene: stale_a, metabolite: atp)
    described_class.retire!(stale_a.id => keep.id)
    expect(GeneMetabolite.where(metabolite: atp).pluck(:gene_id)).to eq([ keep.id ])
  end

  it "deletes a row with no replacement, and its links with it" do
    create(:gene_interaction, genome: genome, source_gene: stale_a, target_gene: target)
    described_class.retire!(stale_a.id => nil)
    expect(Gene.exists?(stale_a.id)).to be(false)
    expect(GeneInteraction.where(genome: genome)).to be_empty
  end
end
