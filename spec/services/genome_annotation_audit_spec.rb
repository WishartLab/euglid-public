require "rails_helper"
require "tempfile"

RSpec.describe GenomeAnnotationAudit do
  let(:map_file) { Tempfile.new([ "cgview", ".json.gz" ]) }
  let(:genome) do
    create(:genome, assembly_info: { "assembly_name" => "GRCh38.p14" },
                    cgview_json_path: map_file.path,
                    sourmash_signature_path: "/nonexistent/genome.sig")
  end
  let(:chr_x) { "NC_000023.11" }
  let(:chr_y) { "NC_000024.10" }

  after { map_file.close! }

  before do
    # The duplicate below is what production held before the locus index; the
    # audit still reports one if it ever appears.
    allow_duplicate_gene_rows!

    create(:chromosome, genome: genome, chr_accession: chr_x, name: "X")
    create(:chromosome, genome: genome, chr_accession: chr_y, name: nil)

    # 1: one row, on the representative transcript, with function.
    create(:gene, genome: genome, gene_id: 1, chromosome_accession: chr_x, gene_type: "PROTEIN_CODING",
                  transcript_accession: "NM_000001.1", uniprot_accession: "P00001",
                  go_biological_processes: [ { "id" => "GO:0008150", "term" => "biological_process" } ],
                  domains: [ { "name" => "SH3", "type" => "Domain", "start" => 12, "end" => 68 } ],
                  pfam_ids: [ "PF00018" ])
    # 2: two rows for one locus from two builds; one names a non-representative
    # isoform. Production stores a missing UniProt accession as "".
    create(:gene, genome: genome, gene_id: 2, chromosome_accession: chr_x, gene_type: "PROTEIN_CODING",
                  transcript_accession: "NM_000002.1", uniprot_accession: "")
    create(:gene, genome: genome, gene_id: 2, chromosome_accession: chr_x, gene_type: "PROTEIN_CODING",
                  transcript_accession: "NM_000022.1")
    # 3: only on a T2T contig that is not one of this genome's chromosomes.
    create(:gene, genome: genome, gene_id: 3, chromosome_accession: "NC_060947.1", gene_type: "PROTEIN_CODING",
                  transcript_accession: "NM_000003.1")
    # 4: pseudoautosomal, a locus on X and on Y; coding by the GFF3 family only.
    create(:gene, genome: genome, gene_id: 4, chromosome_accession: chr_x, gene_type: nil,
                  biotype_family: "PROTEIN_CODING", transcript_accession: "NM_000004.1")
    create(:gene, genome: genome, gene_id: 4, chromosome_accession: chr_y, gene_type: "PROTEIN_CODING",
                  transcript_accession: nil)
    # 5: not protein-coding.
    create(:gene, genome: genome, gene_id: 5, chromosome_accession: chr_x, gene_type: "TRNA",
                  transcript_accession: nil)

    create(:transcript, genome: genome, ncbi_gene_id: "1", chromosome_accession: chr_x,
                        transcript_accession: "NM_000001.1", is_representative: true)
    create(:transcript, genome: genome, ncbi_gene_id: "2", chromosome_accession: chr_x,
                        transcript_accession: "NM_000002.1", is_representative: false)
    create(:transcript, genome: genome, ncbi_gene_id: "2", chromosome_accession: chr_x,
                        transcript_accession: "NM_000022.1", is_representative: true)
    create(:transcript, genome: genome, ncbi_gene_id: "4", chromosome_accession: chr_x,
                        transcript_accession: "NM_000004.1", is_representative: true)
    create(:transcript, genome: genome, ncbi_gene_id: "4", chromosome_accession: chr_y,
                        transcript_accession: "NM_000004.1", is_representative: true)

    # Another genome's row on the same contig and GeneID is not this genome's duplicate.
    create(:gene, gene_id: 2, chromosome_accession: chr_x, gene_type: "PROTEIN_CODING",
                  transcript_accession: "NM_000002.1")
  end

  subject(:row) { described_class.new(genome).call }

  it "returns every column in order" do
    expect(row.keys).to eq(described_class::COLUMNS)
    expect(row).to include("accession" => genome.accession_number, "status" => "complete")
  end

  it "reports which backfills have run" do
    expect(row).to include(
      "chromosome_rows" => 2, "named_chromosomes" => 1, "assembly_metadata" => "yes",
      "transcripts" => 5, "gene_loci_rows" => 1, "annotation_refreshed" => "no",
      "map_file" => "yes", "similarity_file" => "no", "signature_file" => "no"
    )
  end

  it "counts duplicate loci, off-assembly rows and two-contig genes" do
    expect(row).to include(
      "gene_rows" => 7, "loci" => 6, "duplicate_loci" => 1, "duplicate_rows" => 1,
      "no_contig_rows" => 0, "off_assembly_rows" => 1,
      "genes_off_assembly_only" => 1, "genes_on_several_contigs" => 1
    )
  end

  it "counts coverage per protein-coding GeneID" do
    expect(row).to include(
      "coding_genes" => 4, "coding_with_uniprot" => 1, "coding_with_go" => 1,
      "coding_with_domains" => 1, "coding_with_pfam" => 1
    )
  end

  it "compares each coding row with its locus's representative transcript" do
    # Gene 2's first row names NM_000002.1 where the locus's representative is
    # NM_000022.1; gene 3 has no representative on its contig.
    expect(row).to include("coding_rows_not_representative" => 1, "coding_rows_no_representative" => 1)
  end

  it "accepts either representative of a gene annotated in two parts on one contig" do
    # Each GFF3 part has its own representative; the row carries one part's,
    # here the one that sorts second.
    create(:gene, genome: genome, gene_id: 6, chromosome_accession: chr_x, gene_type: "PROTEIN_CODING",
                  transcript_accession: "XM_000066.1")
    create(:transcript, genome: genome, ncbi_gene_id: "6", chromosome_accession: chr_x,
                        transcript_accession: "XM_000006.1", is_representative: true)
    create(:transcript, genome: genome, ncbi_gene_id: "6", chromosome_accession: chr_x,
                        transcript_accession: "XM_000066.1", is_representative: true)

    expect(described_class.new(genome).call).to include("coding_rows_not_representative" => 1)
  end

  it "reports an empty genome as zeros" do
    empty = described_class.new(create(:genome)).call
    expect(empty.values_at("gene_rows", "loci", "coding_genes", "chromosome_rows")).to eq([ 0, 0, 0, 0 ])
    expect(empty["assembly_metadata"]).to eq("no")
  end
end
