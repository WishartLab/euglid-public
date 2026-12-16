require "rails_helper"
require "zip"

RSpec.describe RegulatoryData::CisbpImporter do
  let(:genome) { create(:genome, organism_id: 9606) }
  let(:header) { %w[TF_ID Family_ID TSource_ID Motif_ID MSource_ID DBID TF_Name TF_Species TF_Status Family_Name DBDs] }
  # TF_ID, Motif_ID, TF_Name, TF_Status, Family_Name, DBDs: the columns the importer reads.
  let(:rows) do
    [ [ "T1", "M10695_3.10", "TP53", "D", "p53", "P53" ],
      [ "T2", "M00001_3.10", "ZNF208", "I", "C2H2 ZF", "zf-C2H2" ],   # inferred, listed first in the file
      [ "T2", "M00002_3.10", "ZNF208", "D", "C2H2 ZF", "zf-C2H2" ],
      [ "T2", "M00003_3.10", "ZNF208", "D", "C2H2 ZF", "zf-C2H2" ],   # TRANSFAC-licensed: empty matrix
      [ "T2", "M00004_3.10", "ZNF208", "D", "C2H2 ZF", "zf-C2H2" ],
      [ "T3", ".", "AEBP2", "N", "C2H2 ZF", "zf-C2H2" ],
      [ "T4", "M00005_3.10", "atf1", "D", "bZIP", "bZIP_1" ],         # named by locus tag only
      [ "T5", "M00006_3.10", "DUP", "D", "Homeodomain", "Homeobox" ] ] # two genes share the symbol
  end
  let(:pwm) { "Pos\tA\tC\tG\tT\n1\t0.9\t0.05\t0.03\t0.02\n2\t0.1\t0.1\t0.7\t0.1\n" }

  around do |example|
    Dir.mktmpdir do |dir|
      @archive = File.join(dir, "human.zip")
      example.run
    end
  end

  # The archive's layout as CIS-BP builds it.
  def write_archive
    lines = rows.map do |id, motif, name, status, family, dbds|
      [ id, "F", "TS", motif, "MS", "db", name, "Homo_sapiens", status, family, dbds ].join("\t")
    end
    entries = { "TF_Information.txt" => ([ header.join("\t") ] + lines).join("\n") + "\n",
                "pwms_all_motifs/M00003_3.10.txt" => "Pos\tA\tC\tG\tT\n" }
    %w[M10695_3.10 M00001_3.10 M00002_3.10 M00004_3.10 M00005_3.10 M00006_3.10].each { |id| entries["pwms_all_motifs/#{id}.txt"] = pwm }
    Zip::OutputStream.open(@archive) do |zip|
      entries.each do |name, body|
        zip.put_next_entry(name)
        zip.write(body)
      end
    end
  end

  before do
    create(:gene, genome: genome, symbol: "TP53", gene_id: 7157)
    create(:gene, genome: genome, symbol: "ZNF208", gene_id: 7757)
    create(:gene, genome: genome, symbol: "AEBP2", gene_id: 121_536)
    create(:gene, genome: genome, symbol: nil, locus_tag: "SPOM_ATF1", gene_id: 2_539_400)
    create(:gene, genome: genome, symbol: "DUP", gene_id: 1)
    create(:gene, genome: genome, symbol: "DUP", gene_id: 2)
    RegulatoryMotif.create!(genome: genome, ncbi_gene_id: 7157, matrix_id: "MA0106.3", name: "TP53", tf_family: "p53-related factors",
                            matched_by: "species", pfm: { "A" => [ 1.0 ] })
    write_archive
  end

  def run(prefix: "SPOM_")
    described_class.new(genome: genome, archive_path: @archive, locus_prefix: prefix).run!
  end

  it "gives every listed factor its family, and motifs only to factors JASPAR has none for, measured first" do
    stats = run
    families = RegulatoryFactorFamily.where(genome: genome).order(:ncbi_gene_id)
                                     .map { |f| [ f.ncbi_gene_id, f.family, f.motif_status, f.source_id ] }
    expect(families).to eq([ [ 7157, "p53", "direct", "T1" ], [ 7757, "C2H2 ZF", "direct", "T2" ],
                             [ 121_536, "C2H2 ZF", "none", "T3" ], [ 2_539_400, "bZIP", "direct", "T4" ] ])

    motifs = RegulatoryMotif.where(genome: genome).order(:ncbi_gene_id, :matrix_id).map { |m| [ m.ncbi_gene_id, m.matrix_id, m.matched_by ] }
    expect(motifs).to eq([ [ 7157, "MA0106.3", "species" ],
                           [ 7757, "M00002_3.10", "CIS-BP direct" ], [ 7757, "M00004_3.10", "CIS-BP direct" ],
                           [ 2_539_400, "M00005_3.10", "CIS-BP direct" ] ])
    expect(RegulatoryMotif.find_by(matrix_id: "M00002_3.10"))
      .to have_attributes(tf_family: "C2H2 ZF", name: "ZNF208", pfm: { "A" => [ 0.9, 0.1 ], "C" => [ 0.05, 0.1 ], "G" => [ 0.03, 0.7 ], "T" => [ 0.02, 0.1 ] })
    expect(stats).to have_attributes(factors: 5, families: 4, motifs: 3, direct: 3, inferred: 0)
  end

  it "takes an inferred motif when no measured one is usable, and replaces its own rows on a rerun" do
    rows.reject! { |r| r[1].in?(%w[M00002_3.10 M00004_3.10]) }
    write_archive
    run
    run
    expect(RegulatoryMotif.where(genome: genome, ncbi_gene_id: 7757).pluck(:matrix_id, :matched_by))
      .to eq([ [ "M00001_3.10", "CIS-BP inferred" ] ])
    expect(RegulatoryFactorFamily.where(genome: genome).count).to eq(4)
  end

  it "fails plainly on a missing archive" do
    expect { described_class.new(genome: genome, archive_path: "/nonexistent.zip").run! }.to raise_error(ArgumentError, /not found/)
  end
end
