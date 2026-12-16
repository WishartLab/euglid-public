require "rails_helper"

RSpec.describe RegulatoryData::GoEnrichment do
  let(:genome) { create(:genome) }
  let(:obo) { Tempfile.new([ "go", ".obo" ]).tap { |f| f.write("format-version: 1.2\n"); f.close }.path }
  let(:ok) { instance_double(Process::Status, success?: true) }

  before do
    create(:chromosome, genome: genome, chr_accession: "chrA", sequence_length: 1_000_000)
    tf = create(:gene, genome: genome, gene_id: 100, symbol: "TF", chromosome_accession: "chrA",
                       go_biological_processes: [ { "id" => "GO:0006355", "term" => "regulation of transcription" } ])
    target = create(:gene, genome: genome, gene_id: 200, symbol: "T", chromosome_accession: "chrA",
                           go_biological_processes: [ { "id" => "GO:0007411" }, "GO:0007420" ])
    create(:gene, genome: genome, gene_id: 300, symbol: "Bare", chromosome_accession: "chrA", go_biological_processes: [])
    create(:gene_interaction, genome: genome, source_gene: tf, target_gene: target)
  end

  it "writes annotations and links by Gene ID, runs the script, and replaces the genome's terms" do
    RegulatoryGoTerm.create!(genome: genome, ncbi_gene_id: 1, go_id: "GO:old", name: "stale", targets_with_term: 1,
                             targets_tested: 1, genes_with_term: 1, genes_tested: 1, fold: 1, p_adjusted: 0.01)
    expect(Open3).to receive(:capture3) do |python, script, *args|
      opts = args.each_slice(2).to_h
      expect([ python, script ]).to eq([ "/opt/go/bin/python", described_class::SCRIPT.to_s ])
      expect(File.read(opts["--associations"]).lines.sort).to eq([ "100\tGO:0006355\n", "200\tGO:0007411;GO:0007420\n" ])
      expect(File.read(opts["--regulons"])).to eq("100\t200\n")
      expect(opts["--threads"]).to eq("4")
      File.write(opts["--out"], "100\tGO:0007411\taxon guidance\t12\t40\t150\t9000\t18.000\t1.2e-08\n")
      [ "", "", ok ]
    end

    stats = described_class.new(genome: genome, obo: obo, python: "/opt/go/bin/python", threads: 4).run!

    expect(stats).to have_attributes(annotated_genes: 2, links: 1, factors: 1, terms: 1)
    expect(RegulatoryGoTerm.where(genome: genome).pluck(:ncbi_gene_id, :go_id, :targets_with_term, :p_adjusted))
      .to eq([ [ 100, "GO:0007411", 12, 1.2e-08 ] ])
  end

  it "refuses to run without goatools' Python, and keeps the old terms when the script fails" do
    expect { described_class.new(genome: genome, obo: obo, python: "").run! }.to raise_error(ArgumentError, /GO_ENRICHMENT_PYTHON/)
    RegulatoryGoTerm.create!(genome: genome, ncbi_gene_id: 1, go_id: "GO:keep", name: "kept", targets_with_term: 1,
                             targets_tested: 1, genes_with_term: 1, genes_tested: 1, fold: 1, p_adjusted: 0.01)
    allow(Open3).to receive(:capture3).and_return([ "", "ModuleNotFoundError: No module named 'goatools'\n", instance_double(Process::Status, success?: false) ])
    expect { described_class.new(genome: genome, obo: obo, python: "python3").run! }.to raise_error(/No module named 'goatools'/)
    expect(RegulatoryGoTerm.where(genome: genome).pluck(:go_id)).to eq([ "GO:keep" ])
  end
end
