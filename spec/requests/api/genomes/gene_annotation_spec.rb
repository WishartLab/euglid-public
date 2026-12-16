require "rails_helper"

RSpec.describe "GET /api/geneAnnotation", type: :request do
  let(:genome) { create(:genome, accession_number: "GCF_ANNO_TEST.1") }
  let!(:gene) do
    create(:gene, genome: genome, gene_id: 851_203, symbol: "SNC1",
                  chromosome_accession: "NC_001133.9",
                  transcript_accession: "NM_001178175.1")
  end

  def structure_for(gene_id: 851_203, contig: "NC_001133.9")
    get "/api/geneAnnotation", params: { geneID: gene_id, chromosomeAccession: contig }
    JSON.parse(response.body)
  end

  it "returns the gene row" do
    body = structure_for
    expect(response).to have_http_status(:ok)
    expect(body["symbol"]).to eq("SNC1")
  end

  it "carries the biotype and cross-references the gene-locus pass recorded" do
    expect(structure_for["xrefs"]).to be_nil   # before the pass

    gene.update!(biotype: "protein_coding", biotype_family: "PROTEIN_CODING",
                 xrefs: { "GeneID" => "851203", "SGD" => "S000000028" })

    body = structure_for
    expect(body["biotype"]).to eq("protein_coding")
    expect(body["biotype_family"]).to eq("PROTEIN_CODING")
    expect(body["xrefs"]).to eq("GeneID" => "851203", "SGD" => "S000000028")
  end

  it "names the chromosome once the assembly metadata backfill has, and not before" do
    expect(structure_for["chromosome_name"]).to be_nil

    create(:chromosome, genome: genome, chr_accession: "NC_001133.9", name: "I", molecule_type: "Chromosome")
    body = structure_for
    expect(body["chromosome_name"]).to eq("I")
    expect(body["chromosome_molecule_type"]).to eq("Chromosome")
  end

  it "lists the gene's PathBank pathways by name, and none before any are linked" do
    expect(structure_for["pathways"]).to eq([])

    glycolysis = Pathway.create!(name: "Glycolysis", smpdb_id: "SMP0000040")
    citrate = Pathway.create!(name: "Citric Acid Cycle", smpdb_id: "SMP0000057")
    Pathway.create!(name: "Unrelated", smpdb_id: "SMP0000001")
    gene.pathways << glycolysis << citrate

    expect(structure_for["pathways"]).to eq([
      { "name" => "Citric Acid Cycle", "smpdb_id" => "SMP0000057" },
      { "name" => "Glycolysis", "smpdb_id" => "SMP0000040" }
    ])
  end

  it "reports no transcripts for a genome that has not had the structure pass" do
    body = structure_for
    expect(body["transcript_count"]).to eq(0)
    expect(body["transcripts"]).to eq([])
  end

  context "with gene structures loaded" do
    let!(:transcript) do
      create(:transcript, genome: genome, gene: gene,
                          chromosome_accession: "NC_001133.9",
                          ncbi_gene_id: "851203",
                          transcript_accession: "NM_001178175.1",
                          exons: [ [ 100, 200 ], [ 300, 400 ] ], exon_count: 2,
                          cds: [ [ 150, 200 ], [ 300, 340 ] ], utr5: [ [ 100, 149 ] ], utr3: [ [ 341, 400 ] ],
                          tags: [ "RefSeq Select" ], start: 100, stop: 400, is_representative: true)
    end

    it "includes the exon/intron structure the gene card shows" do
      body = structure_for
      expect(body["transcript_count"]).to eq(1)

      t = body["transcripts"].first
      expect(t["exon_count"]).to eq(2)
      expect(t["intron_count"]).to eq(1)
      expect(t["spliced_length"]).to eq(202)
      expect(t["coding_length"]).to eq(92)
      expect(t["is_representative"]).to be(true)
      # The isoform selector marks NCBI's own choice.
      expect(t["tags"]).to eq([ "RefSeq Select" ])
      # The gene model draws the UTRs thin and the CDS thick.
      expect(t["cds"]).to eq([ [ 150, 200 ], [ 300, 340 ] ])
      expect(t["utr5"]).to eq([ [ 100, 149 ] ])
      expect(t["utr3"]).to eq([ [ 341, 400 ] ])
    end

    it "puts the representative transcript first" do
      create(:transcript, genome: genome, gene: gene,
                          chromosome_accession: "NC_001133.9",
                          ncbi_gene_id: "851203", transcript_gff_id: "rna-alt",
                          transcript_accession: "NM_ALT.1",
                          exons: [ [ 100, 400 ] ], exon_count: 1,
                          start: 100, stop: 400, is_representative: false)

      body = structure_for
      expect(body["transcript_count"]).to eq(2)
      expect(body["transcripts"].first["is_representative"]).to be(true)
    end

    # A genome whose rows predate genomes:refresh_annotation can have its
    # transcripts linked to another row of the same gene. Matching on the stable
    # NCBI identifiers is what keeps the card from showing an empty Structure
    # section.
    it "finds the structure when the transcript is linked to another row of the gene" do
      other_row = create(:gene, genome: genome, gene_id: 851_203, symbol: "SNC1",
                                chromosome_accession: "NC_060925.1", transcript_accession: nil)
      transcript.update!(gene_id: other_row.id)

      body = structure_for
      expect(body["transcript_count"]).to eq(1)
      expect(body["transcripts"].first["exon_count"]).to eq(2)
    end

    # A row is one locus. A pseudoautosomal gene's X and Y loci share the
    # GeneID, and each card lists only its own contig's transcripts.
    it "lists only the transcripts on the row's own contig" do
      create(:transcript, genome: genome, ncbi_gene_id: "851203",
                          transcript_accession: "NM_001178175.1",
                          chromosome_accession: "NC_000024.10")

      expect(structure_for["transcript_count"]).to eq(1)
    end

    it "finds the structure when the transcript has no gene foreign key at all" do
      transcript.update!(gene_id: nil)

      body = structure_for
      expect(body["transcript_count"]).to eq(1)
      expect(body["transcripts"].first["exon_count"]).to eq(2)
    end

    it "does not leak another genome's transcripts" do
      other = create(:genome, accession_number: "GCF_ANNO_OTHER.1")
      create(:transcript, genome: other, ncbi_gene_id: "851203",
                          transcript_accession: "NM_001178175.1",
                          chromosome_accession: "NC_001133.9")

      expect(structure_for["transcript_count"]).to eq(1)
    end
  end

  it "404s for an unknown gene" do
    get "/api/geneAnnotation", params: { geneID: 999_999, chromosomeAccession: "NC_001133.9" }
    expect(response).to have_http_status(:not_found)
  end

  describe "genome scoping" do
    # GRCh38 and T2T carry the same GeneIDs. A click on GRCh38's chr8 for a
    # gene whose GRCh38 row is missing must not open the T2T genome's row.
    let(:grch38) { create(:genome, accession_number: "GCF_000001405.40") }
    let(:t2t)    { create(:genome, accession_number: "GCF_009914755.1") }

    before do
      create(:chromosome, genome: grch38, chr_accession: "NC_000008.11")
      create(:chromosome, genome: t2t, chr_accession: "NC_060932.1")
      create(:gene, genome: t2t, gene_id: 105_375_852, chromosome_accession: "NC_060932.1", symbol: "T2T-copy")
    end

    it "never answers a click with another genome's row" do
      get "/api/geneAnnotation", params: { geneID: 105_375_852, chromosomeAccession: "NC_000008.11" }
      expect(response).to have_http_status(:not_found)
    end

    it "falls back to the same genome's row for the GeneID on another contig" do
      create(:gene, genome: grch38, gene_id: 105_375_852, chromosome_accession: "NC_000024.10", symbol: "chrY-copy")
      body = structure_for(gene_id: 105_375_852, contig: "NC_000008.11")
      expect(body["symbol"]).to eq("chrY-copy")
    end

    it "honours an explicit accession when two genomes share the contig and GeneID" do
      create(:gene, genome: grch38, gene_id: 105_375_852, chromosome_accession: "NC_060932.1", symbol: "GRCh38-row")
      get "/api/geneAnnotation",
          params: { geneID: 105_375_852, chromosomeAccession: "NC_060932.1", accession: "GCF_000001405.40" }
      expect(JSON.parse(response.body)["symbol"]).to eq("GRCh38-row")
    end
  end
end
