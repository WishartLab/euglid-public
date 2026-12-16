require "rails_helper"
require "tempfile"

RSpec.describe ReferenceListReconciler do
  let(:header) do
    [ "Assembly Name", "Assembly Accession", "Assembly Paired Assembly Accession",
      "Organism Name", "Organism Taxonomic ID" ]
  end

  def entry(accession, paired: nil, taxid: nil)
    described_class::Entry.new(accession: accession, paired: paired, taxid: taxid)
  end

  def plan(entries)
    described_class.new(entries).plan
  end

  def decision_for(plan, genome)
    plan.decisions.find { |d| d.genome.id == genome.id }
  end

  describe ".read" do
    it "reads the NCBI Datasets columns and tolerates stray quotes in free text" do
      file = Tempfile.new([ "refs", ".tsv" ])
      file.write(header.join("\t") + "\n")
      file.write([ "ASM2694v1", "GCF_000026945.1", "GCA_000026945.1", "Candida \"dubliniensis\" CD36", "573826" ].join("\t") + "\n")
      file.write([ "x", "", "", "blank accession", "1" ].join("\t") + "\n")
      file.close

      expect(described_class.read(file.path)).to eq([ entry("GCF_000026945.1", paired: "GCA_000026945.1", taxid: "573826") ])
    ensure
      file&.unlink
    end

    it "refuses a file without an accession column" do
      file = Tempfile.new([ "refs", ".tsv" ])
      file.write("Organism Name\tTaxid\nyeast\t4932\n")
      file.close

      expect { described_class.read(file.path) }.to raise_error(ArgumentError, /Assembly Accession/)
    ensure
      file&.unlink
    end
  end

  it "keeps genomes listed by either accession" do
    by_refseq = create(:genome, accession_number: "GCF_000001405.40")
    by_genbank = create(:genome, accession_number: "GCF_000146045.2", paired_accession: "GCA_000146045.2")

    result = plan([ entry("GCF_000001405.40"), entry("GCF_999999999.1", paired: "GCA_000146045.2") ])

    expect(result.kept).to contain_exactly(by_refseq, by_genbank)
    expect(result.decisions).to be_empty
  end

  it "retires a seeded older version now, recording the listed version as its replacement" do
    old = create(:genome, accession_number: "GCF_002706865.1", status: "reference")

    d = decision_for(plan([ entry("GCF_002706865.3") ]), old)

    expect(d).to have_attributes(action: :suppress, superseded_by: "GCF_002706865.3",
                                 reason: "Older version of GCF_002706865.3")
  end

  it "keeps a complete older assembly live until its replacement is built" do
    old = create(:genome, accession_number: "GCF_000208745.1", organism_id: 3641)

    d = decision_for(plan([ entry("GCF_053813885.1", taxid: "3641") ]), old)
    expect(d).to have_attributes(action: :defer, superseded_by: "GCF_053813885.1",
                                 reason: "Replaced by GCF_053813885.1 (same taxon)")

    create(:genome, accession_number: "GCF_053813885.1", organism_id: 3641)
    expect(decision_for(plan([ entry("GCF_053813885.1", taxid: "3641") ]), old).action).to eq(:suppress)
  end

  it "retires genomes with no relative on the list, complete or not" do
    dingo = create(:genome, accession_number: "GCF_003254725.2", organism_id: 286419)
    failed = create(:genome, accession_number: "GCF_000150535.2", status: "failed")

    result = plan([ entry("GCF_000001405.40", taxid: "9606") ])

    [ dingo, failed ].each do |g|
      expect(decision_for(result, g)).to have_attributes(action: :suppress, superseded_by: nil,
                                                         reason: "Not on the reference list")
    end
  end

  it "leaves suppressed genomes alone, flagging any that are back on the list" do
    back = create(:genome, accession_number: "GCF_000340665.2", status: "suppressed")
    create(:genome, accession_number: "GCF_018350155.1", status: "suppressed")

    result = plan([ entry("GCF_000340665.2") ])

    expect(result.decisions).to be_empty
    expect(result.suppressed_on_list).to eq([ back ])
  end

  it "lists the assemblies with no complete genome, with their row status" do
    create(:genome, accession_number: "GCF_000001405.40")
    create(:genome, accession_number: "GCF_000816755.2", status: "failed")

    missing = plan([ entry("GCF_000001405.40"), entry("GCF_000816755.2"), entry("GCF_030384665.1") ]).missing

    expect(missing.map { |m| [ m.entry.accession, m.status ] })
      .to eq([ [ "GCF_000816755.2", "failed" ], [ "GCF_030384665.1", nil ] ])
  end
end
