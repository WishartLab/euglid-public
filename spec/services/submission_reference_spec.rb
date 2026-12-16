require "rails_helper"

RSpec.describe SubmissionReference do
  around do |example|
    Dir.mktmpdir do |tmp|
      @tmp = tmp
      example.run
    end
  end

  let!(:genome) do
    fasta = File.join(@tmp, "reference.fa")
    File.write(fasta, ">c1\nACGTACGTACGT\n")
    Genome.create!(accession_number: "GCF_000146045.2", status: "complete", reference_fasta_path: fasta)
  end

  let!(:coding_gene) do
    genome.genes.create!(
      symbol: "ABC1", name: "abc", gene_type: "protein-coding", chromosome_accession: "c1",
      start: 1, stop: 12, orientation: "minus", protein_sequence: "MKV*", protein_accession: "XP_1",
      uniprot_accession: "P12345", protein_name_full: "ABC transporter 1"
    )
  end

  let!(:noncoding_gene) do
    genome.genes.create!(
      name: "lnc-1", gene_type: "lncRNA", chromosome_accession: "c1",
      start: 2, stop: 6, orientation: "plus", gene_function: "No description available"
    )
  end

  def read_records(path)
    File.readlines(path).map { |line| JSON.parse(line) }
  end

  it "names the reference's contigs and their molecule types for the report" do
    genome.chromosomes.create!(chr_accession: "c1", name: "I", molecule_type: "Chromosome")
    genome.chromosomes.create!(chr_accession: "mt1", name: "MT", molecule_type: "Mitochondrion")

    contigs = described_class.prepare!("GCF_000146045.2", @tmp)[:provenance][:reference_contigs]

    expect(contigs).to contain_exactly(
      { accession: "c1", name: "I", molecule_type: "Chromosome" },
      { accession: "mt1", name: "MT", molecule_type: "Mitochondrion" }
    )
  end

  it "passes the reference's taxonomy, which chooses the completeness marker set" do
    genome.update!(kingdom: "Fungi", phylum: "Ascomycota", class_name: "Saccharomycetes")

    taxonomy = described_class.prepare!("GCF_000146045.2", @tmp)[:provenance][:taxonomy]

    expect(taxonomy).to eq(kingdom: "Fungi", phylum: "Ascomycota", class_name: "Saccharomycetes")
  end

  it "exports coordinates, transferred annotation, and the representative CDS" do
    genome.transcripts.create!(
      gene: coding_gene, chromosome_accession: "c1", start: 1, stop: 12, orientation: "minus",
      cds: [ [ 1, 3 ], [ 7, 12 ] ], exons: [ [ 1, 3 ], [ 7, 12 ] ], is_representative: true
    )
    genome.transcripts.create!(
      gene: coding_gene, chromosome_accession: "c1", start: 1, stop: 12, orientation: "minus",
      cds: [ [ 1, 12 ] ], exons: [ [ 1, 12 ] ], is_representative: false
    )

    inputs = described_class.prepare!("GCF_000146045.2", @tmp)

    records = read_records(inputs[:reference_genes_path]).index_by { |r| r["id"] }
    expect(records[coding_gene.id]).to include(
      "name" => "ABC1", "contig" => "c1", "start" => 1, "stop" => 12, "strand" => -1,
      "cds" => [ [ 1, 3 ], [ 7, 12 ] ], "product" => "ABC transporter 1",
      "protein_accession" => "XP_1", "uniprot_accession" => "P12345"
    )
    # A gene without a representative transcript keeps its row coordinates.
    expect(records[noncoding_gene.id]).to include("contig" => "c1", "start" => 2, "stop" => 6, "strand" => 1)
    # The placeholder description is not a product, and a gene without a
    # representative coding model carries no CDS to assess.
    expect(records[noncoding_gene.id]).to include("name" => "lnc-1", "product" => nil)
    expect(records[noncoding_gene.id]).not_to have_key("cds")

    protein_fasta = File.read(inputs[:reference_proteins_path])
    expect(protein_fasta).to eq(">#{coding_gene.id}\nMKV\n")
    expect(Dir.glob(File.join(@tmp, "*.tmp"))).to be_empty
  end

  it "keeps partial transcripts' CDS but drops pseudogene models, and passes the genetic code" do
    # NCBI flags UTR-less mRNAs (every yeast mRNA) as partial transcripts; the
    # CDS is still complete and the bioservice validates it against the
    # reference sequence itself.
    genome.transcripts.create!(
      gene: coding_gene, chromosome_accession: "c1", start: 1, stop: 12, orientation: "minus",
      cds: [ [ 1, 12 ] ], exons: [ [ 1, 12 ] ], is_representative: true, partial: true, transl_table: 3
    )
    genome.transcripts.create!(
      gene: noncoding_gene, chromosome_accession: "c1", start: 2, stop: 6, orientation: "plus",
      cds: [ [ 2, 6 ] ], exons: [ [ 2, 6 ] ], is_representative: true, pseudo: true
    )

    inputs = described_class.prepare!("GCF_000146045.2", @tmp)

    records = read_records(inputs[:reference_genes_path]).index_by { |r| r["id"] }
    expect(records[coding_gene.id]).to include("cds" => [ [ 1, 12 ] ], "transl_table" => 3)
    # The pseudogene transcript still defines the locus, without a coding model.
    expect(records[noncoding_gene.id]).to include("start" => 2, "stop" => 6)
    expect(records[noncoding_gene.id]).not_to have_key("cds")
  end

  it "exports one locus per GeneID, keeps the longest protein, and finds the CDS through the GeneID" do
    allow_duplicate_gene_rows!
    coding_gene.update!(gene_id: 4242)
    duplicate = genome.genes.create!(
      symbol: "ABC1", gene_id: 4242, chromosome_accession: "c1", start: 1, stop: 12, orientation: "minus",
      protein_sequence: "MKVLLQ"
    )
    genome.genes.create!(symbol: "ABC1", gene_id: 4242, chromosome_accession: "c1", start: nil, stop: nil, orientation: "minus")
    # The transcript is linked to the losing duplicate row, as the ingester's
    # first-match linkage can do; the NCBI GeneID must still connect it.
    genome.transcripts.create!(
      gene: coding_gene, ncbi_gene_id: "4242", chromosome_accession: "c1", start: 1, stop: 12, orientation: "minus",
      cds: [ [ 1, 12 ] ], exons: [ [ 1, 12 ] ], is_representative: true
    )

    inputs = described_class.prepare!("GCF_000146045.2", @tmp)

    records = read_records(inputs[:reference_genes_path])
    expect(records.map { |r| r["name"] }).to contain_exactly("ABC1", "lnc-1")
    winner = records.find { |r| r["name"] == "ABC1" }
    expect(winner).to include("id" => duplicate.id, "gene_id" => 4242, "cds" => [ [ 1, 12 ] ])
    expect(File.read(inputs[:reference_proteins_path])).to eq(">#{duplicate.id}\nMKVLLQ\n")
    expect(inputs[:stats]).to eq(loci: 2, duplicate_rows: 1, rows_without_coordinates: 1)
  end

  it "lets the representative transcript define the locus" do
    # The row is one transcript's span; the representative isoform is longer
    # and, for some references, the row even sits on another assembly's contig.
    coding_gene.update!(chromosome_accession: "NC_060934.1", start: 500, stop: 900)
    genome.transcripts.create!(
      gene: coding_gene, chromosome_accession: "c1", start: 1, stop: 12, orientation: "plus",
      cds: [ [ 2, 10 ] ], exons: [ [ 1, 12 ] ], is_representative: true
    )

    inputs = described_class.prepare!("GCF_000146045.2", @tmp)

    record = read_records(inputs[:reference_genes_path]).find { |r| r["id"] == coding_gene.id }
    expect(record).to include("contig" => "c1", "start" => 1, "stop" => 12, "strand" => 1, "cds" => [ [ 2, 10 ] ])
  end

  it "passes the .fai index path only when it exists" do
    inputs = described_class.prepare!("GCF_000146045.2", @tmp)
    expect(inputs[:reference_fai_path]).to be_nil

    fai = File.join(@tmp, "reference.fa.fai")
    File.write(fai, "c1\t12\t4\t12\t13\n")
    genome.update!(reference_fai_path: fai)
    expect(described_class.prepare!("GCF_000146045.2", @tmp)[:reference_fai_path]).to eq(fai)
  end

  it "passes the reference's sourmash sketch only when it exists, for the contamination screen" do
    genome.update!(sourmash_signature_path: File.join(@tmp, "missing.sig"))
    expect(described_class.prepare!("GCF_000146045.2", @tmp)[:reference_signature_path]).to be_nil

    signature = File.join(@tmp, "genome.sig")
    File.write(signature, "[]")
    genome.update!(sourmash_signature_path: signature)
    expect(described_class.prepare!("GCF_000146045.2", @tmp)[:reference_signature_path]).to eq(signature)
  end

  it "reports no protein artifact when the reference stores no protein sequences" do
    coding_gene.update!(protein_sequence: nil)

    inputs = described_class.prepare!("GCF_000146045.2", @tmp)

    expect(inputs[:reference_proteins_path]).to be_nil
    expect(File.exist?(File.join(@tmp, "reference_proteins.faa"))).to be(false)
    expect(File.exist?(inputs[:reference_genes_path])).to be(true)
  end

  it "fails explicitly without gene annotations" do
    genome.genes.delete_all

    expect { described_class.prepare!("GCF_000146045.2", @tmp) }
      .to raise_error(RuntimeError, /no gene annotations/)
    expect(Dir.glob(File.join(@tmp, "reference_*"))).to be_empty
  end
end
