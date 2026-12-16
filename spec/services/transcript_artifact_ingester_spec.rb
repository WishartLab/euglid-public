require "rails_helper"

RSpec.describe TranscriptArtifactIngester do
  let(:genome) { create(:genome, accession_number: "GCF_TX_TEST.1") }
  let!(:chromosome) do
    create(:chromosome, genome: genome, chr_accession: "NC_001133.9",
                        genome_accession: genome.accession_number)
  end
  let(:artifact) { Rails.root.join("tmp", "transcripts_spec_#{SecureRandom.hex(4)}.jsonl") }

  def record(**overrides)
    {
      "chromosome_accession" => "NC_001133.9",
      "transcript_accession" => "NM_001178175.1",
      "transcript_gff_id"    => "rna-NM_001178175.1",
      "gene_gff_id"          => "gene-YAL030W",
      "protein_accession"    => "NP_009372.1",
      "ncbi_gene_id"         => "851203",
      "gene_symbol"          => "SNC1",
      "locus_tag"            => "YAL030W",
      "feature_type"         => "mRNA",
      "gene_biotype"         => "protein_coding",
      "product"              => "SNAP receptor SNC1",
      "start"                => 87_286,
      "stop"                 => 87_752,
      "orientation"          => "plus",
      "exons"                => [ [ 87_286, 87_387 ], [ 87_501, 87_752 ] ],
      "cds"                  => [ [ 87_286, 87_387 ], [ 87_501, 87_752 ] ],
      "utr5"                 => [],
      "utr3"                 => [],
      "cds_phases"           => [ 0, 0 ],
      "exon_count"           => 2,
      "coding_start"         => 87_286,
      "coding_stop"          => 87_752,
      "pseudo"               => false,
      "partial"              => true,
      "is_representative"    => true,
      "tags"                 => []
    }.merge(overrides.transform_keys(&:to_s))
  end

  def write(*records)
    File.write(artifact, records.map { |r| JSON.generate(r) }.join("\n") + "\n")
    artifact.to_s
  end

  after { File.delete(artifact) if File.exist?(artifact) }

  it "loads transcripts with their exon structure intact" do
    result = described_class.new(genome, write(record)).ingest!

    expect(result.inserted).to eq(1)
    tx = genome.transcripts.sole
    expect(tx.exons).to eq([ [ 87_286, 87_387 ], [ 87_501, 87_752 ] ])
    expect(tx.exon_count).to eq(2)
    expect(tx.cds_phases).to eq([ 0, 0 ])
    expect(tx.partial).to be(true)
    expect(tx.chromosome_id).to eq(chromosome.id)
    expect(tx.genome_accession).to eq(genome.accession_number)
  end

  it "links a transcript to its Gene row by transcript accession" do
    gene = create(:gene, genome: genome, transcript_accession: "NM_001178175.1")
    described_class.new(genome, write(record)).ingest!

    expect(genome.transcripts.sole.gene_id).to eq(gene.id)
    expect(gene.transcripts.count).to eq(1)
  end

  # A gene row is one locus. A pseudoautosomal gene has one on X and one on Y
  # with the same GeneID and transcript accession, and each keeps its own
  # transcript.
  it "links each transcript to the gene row for its own locus" do
    create(:chromosome, genome: genome, chr_accession: "NC_000024.10")
    on_x = create(:gene, genome: genome, gene_id: 851_203, chromosome_accession: "NC_001133.9",
                         transcript_accession: "NM_001178175.1")
    on_y = create(:gene, genome: genome, gene_id: 851_203, chromosome_accession: "NC_000024.10",
                         transcript_accession: nil)
    described_class.new(genome, write(
      record,
      record(chromosome_accession: "NC_000024.10", transcript_gff_id: "rna-NM_001178175.1-2")
    )).ingest!

    expect(genome.transcripts.pluck(:chromosome_accession, :gene_id))
      .to contain_exactly([ "NC_001133.9", on_x.id ], [ "NC_000024.10", on_y.id ])
  end

  # The NCBI gene id matches every isoform, so it is the fallback when the Gene
  # row was persisted against a different transcript of the same gene.
  it "falls back to the NCBI gene id when the transcript accession does not match" do
    gene = create(:gene, genome: genome, gene_id: 851_203, transcript_accession: "NM_OTHER.1")
    described_class.new(genome, write(record)).ingest!

    expect(genome.transcripts.sole.gene_id).to eq(gene.id)
  end

  it "counts transcripts with no matching Gene row instead of dropping them" do
    result = described_class.new(genome, write(record)).ingest!

    expect(result.skipped_no_gene).to eq(1)
    expect(genome.transcripts.sole.gene_id).to be_nil
  end

  it "counts transcripts on a contig that was never persisted" do
    result = described_class.new(
      genome, write(record(chromosome_accession: "NW_UNPLACED.1", transcript_gff_id: "rna-x"))
    ).ingest!

    expect(result.skipped_no_chromosome).to eq(1)
    expect(genome.transcripts.sole.chromosome_id).to be_nil
  end

  # GFF3 feature ids are not stable across annotation releases, so an additive
  # upsert would accumulate two releases of isoforms for the same gene.
  it "replaces the genome's existing transcripts rather than accumulating them" do
    create(:transcript, genome: genome, transcript_gff_id: "rna-STALE.1")
    expect(genome.transcripts.count).to eq(1)

    described_class.new(genome, write(record)).ingest!

    expect(genome.transcripts.count).to eq(1)
    expect(genome.transcripts.sole.transcript_gff_id).to eq("rna-NM_001178175.1")
  end

  it "leaves other genomes' transcripts alone" do
    other = create(:genome, accession_number: "GCF_OTHER.1")
    create(:transcript, genome: other)

    described_class.new(genome, write(record)).ingest!

    expect(other.transcripts.count).to eq(1)
  end

  it "skips duplicate and blank GFF ids so the unique index cannot be violated" do
    result = described_class.new(
      genome, write(record, record, record(transcript_gff_id: nil))
    ).ingest!

    expect(result.inserted).to eq(1)
    expect(result.duplicates).to eq(2)
  end

  it "deletes the artifact once it has been ingested" do
    path = write(record)
    described_class.new(genome, path).ingest!
    expect(File.exist?(path)).to be(false)
  end

  it "raises rather than reporting an empty success when the artifact is missing" do
    expect { described_class.new(genome, "/nonexistent/transcripts.jsonl").ingest! }
      .to raise_error(ArgumentError, /missing/)
  end
end
