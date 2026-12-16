require "rails_helper"

RSpec.describe RegulatoryData::MotifImporter do
  let(:genome) { create(:genome, organism_id: organism) }
  let(:organism) { 9606 }
  # Held for the whole example: an unreferenced Tempfile is deleted when it is garbage-collected.
  let(:sqlite_file) { Tempfile.new([ "jaspar", ".sqlite" ]).tap(&:close) }
  let(:sqlite) { sqlite_file.path }
  let(:pfm_rows) { %w[1 2 3 4 5].flat_map { |id| %w[A C G T].map { |base| [ id, base, "1.0 2.0 3.0" ] } } }
  # MATRIX id, matrix id, name, taxa, UniProt, class, family, tax group
  let(:matrix_rows) do
    [ [ "1", "MA0106.3", "TP53", "9606", "P04637", "p53 domain factors", "p53-related factors", "vertebrates" ],
      [ "2", "MA0006.1", "Ahr::Arnt", "9606", "P35869,P27540", "PAS domain factors / bHLH", "PAS", "vertebrates" ],
      [ "3", "MA0007.3", "Ar", "10090", "P19091", "Nuclear receptors", "Steroid hormone receptors (NR3)", "vertebrates" ],
      [ "4", "MA0013.1", "br", "7227", "Q24206", "C2H2 zinc finger factors", "Three-zinc-finger", "insects" ],
      [ "5", "MA0899.1", "Sox2", "9606", "P48431", "HMG domain", "SOX-related factors", "vertebrates" ] ]
  end

  def run(genome)
    importer = described_class.new(genome: genome, sqlite_path: sqlite)
    allow(importer).to receive(:query) { |sql| sql.start_with?("SELECT ID, row") ? pfm_rows : matrix_rows }
    importer.run!
  end

  it "matches the genome's own matrices by UniProt accession or name, and a dimer to both genes" do
    tp53 = create(:gene, genome: genome, symbol: "TP53", gene_id: 7157)
    create(:gene, genome: genome, symbol: "AHR", gene_id: 196, uniprot_accession: "P35869")
    create(:gene, genome: genome, symbol: "ARNT", gene_id: 405)
    stats = run(genome)

    motifs = RegulatoryMotif.where(genome: genome).order(:ncbi_gene_id, :matrix_id)
    expect(motifs.map { |m| [ m.ncbi_gene_id, m.matrix_id, m.matched_by ] })
      .to eq([ [ 196, "MA0006.1", "species" ], [ 405, "MA0006.1", "species" ], [ 7157, "MA0106.3", "species" ] ])
    expect(motifs.last).to have_attributes(tf_family: "p53-related factors", matrix_taxon_ids: [ 9606 ],
                                           pfm: { "A" => [ 1.0, 2.0, 3.0 ], "C" => [ 1.0, 2.0, 3.0 ], "G" => [ 1.0, 2.0, 3.0 ], "T" => [ 1.0, 2.0, 3.0 ] })
    expect(tp53).to be_persisted
    expect(stats).to have_attributes(genes: 3, motifs: 3, by_species: 3, by_group: 0)
  end

  context "for a species JASPAR barely covers (rat)" do
    let(:organism) { 10116 }

    it "borrows matrices of its taxon group by symbol, never another group's, and replaces on rerun" do
      create(:gene, genome: genome, symbol: "Sox2", gene_id: 499593)
      create(:gene, genome: genome, symbol: "Ar", gene_id: 24208)
      create(:gene, genome: genome, symbol: "br", gene_id: 1)
      run(genome)
      run(genome)
      expect(RegulatoryMotif.where(genome: genome).pluck(:ncbi_gene_id, :matrix_id, :matched_by)).to contain_exactly(
        [ 499593, "MA0899.1", "taxon group" ], [ 24208, "MA0007.3", "taxon group" ])
    end
  end

  it "leaves a symbol shared by two genes unmatched" do
    create(:gene, genome: genome, symbol: "TP53", gene_id: 7157)
    create(:gene, genome: genome, symbol: "TP53", gene_id: 99)
    run(genome)
    expect(RegulatoryMotif.where(genome: genome)).to be_empty
  end
end
