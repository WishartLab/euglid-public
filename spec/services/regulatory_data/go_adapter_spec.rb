require "rails_helper"
require "zlib"

RSpec.describe RegulatoryData::GoAdapter do
  def gaf(*rows) = rows.map { |r| r.join("\t") + "\n" }.join
  def row(db, id, symbol, qualifier, term, ref, code, extension)
    [ db, id, symbol, qualifier, term, ref, code, "", "F", "", "", "protein", "taxon:7227", "20240101", "FlyBase", extension, "" ]
  end

  around do |example|
    Dir.mktmpdir do |dir|
      @dir = Pathname.new(dir)
      example.run
    end
  end

  def records(gaf_text, gene_info: nil)
    path = @dir.join("fly.gaf.gz")
    Zlib::GzipWriter.open(path.to_s) { |gz| gz.write("!gaf-version: 2.2\n" + gaf_text) }
    Zlib::GzipWriter.open(@dir.join("fly.gene_info.gz").to_s) { |gz| gz.write(gene_info) } if gene_info
    described_class.new(tsv_paths: [ path.to_s ]).each_record.to_a
  end

  let(:gene_info) do
    "#tax_id\tGeneID\tSymbol\tLocusTag\tSynonyms\tdbXrefs\n" \
      "7227\t33392\taop\t-\t-\tFLYBASE:FBgn0000097\n7227\t12798133\tttk\t-\t-\tFLYBASE:FBgn0262370|AllianceGenome:FB:FBgn0262370\n"
  end

  it "signs a pair from the term and maps model-organism IDs to NCBI Gene IDs" do
    rec = records(gaf(row("FB", "FBgn0000097", "aop", "enables", "GO:0001227", "PMID:16377567", "IDA", "has_input(FB:FBgn0262370)")),
                  gene_info: gene_info).sole
    expect(rec).to have_attributes(source_ncbi_id: 33392, target_ncbi_id: 12798133, source_symbol: "aop",
                                   interaction_type: "represses", confidence: "medium", pubmed_ids: %w[16377567], source_db: "go")
    expect(rec.evidence).to eq("GO: DNA-binding transcription repressor activity, RNA polymerase II-specific (IDA; FlyBase)")
  end

  it "merges a pair's annotations, and opposite terms leave it unsigned" do
    rec = records(gaf(
      row("FB", "FBgn0000097", "aop", "involved_in", "GO:0045944", "PMID:1", "IMP", "has_input(FB:FBgn0262370)"),
      row("FB", "FBgn0000097", "aop", "involved_in", "GO:0000122", "PMID:2|FB:FBrf1", "IGI", "has_input(FB:FBgn0262370),occurs_in(CL:1)")
    ), gene_info: gene_info).sole
    expect(rec).to have_attributes(interaction_type: "binds", confidence: "high", pubmed_ids: %w[1 2])
  end

  it "skips NOT and electronic annotations, unsigned terms and extensions without a gene" do
    expect(records(gaf(
      row("FB", "FBgn0000097", "aop", "NOT|enables", "GO:0001227", "PMID:3", "IDA", "has_input(FB:FBgn0262370)"),
      row("FB", "FBgn0000097", "aop", "enables", "GO:0001227", "PMID:4", "IEA", "has_input(FB:FBgn0262370)"),
      row("FB", "FBgn0000097", "aop", "enables", "GO:0003677", "PMID:5", "IDA", "has_input(FB:FBgn0262370)"),
      row("FB", "FBgn0000097", "aop", "enables", "GO:0001227", "PMID:6", "IDA", "occurs_in(CL:0000540)")
    ), gene_info: gene_info)).to be_empty
  end

  it "passes UniProtKB IDs on for the ingester to resolve, without isoform suffixes" do
    rec = records(gaf(row("UniProtKB", "P04637", "TP53", "enables", "GO:0001228", "PMID:7", "IDA",
                          "has_input(UniProtKB:P38936-2)"))).sole
    expect(rec).to have_attributes(source_uniprot: "P04637", target_uniprot: "P38936", source_symbol: "TP53")
  end
end
