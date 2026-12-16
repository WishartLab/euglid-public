require "rails_helper"
require "tmpdir"

# Production's GENOMES_DIR is a symlink to the real tree and stored paths use
# both spellings, so the fixture tree is reached through a symlink too.
RSpec.describe GenomeSuppression do
  around do |example|
    Dir.mktmpdir do |dir|
      @real = File.join(dir, "euglid-data", "genomes")
      @link = File.join(dir, "genomes")
      FileUtils.mkdir_p(@real)
      File.symlink(@real, @link)
      example.run
    end
  end

  let(:suppression) { described_class.new(genomes_root: @link) }
  let(:suppressed_root) { File.join(File.dirname(@real), "genomes-suppressed") }

  def genome_with_folder(accession, group: "plants", status: "complete")
    folder = File.join(@real, group, accession)
    FileUtils.mkdir_p(folder)
    File.write(File.join(folder, "cgview.json.gz"), "map")
    File.write(File.join(folder, "#{accession}.fna.gz"), "fasta")
    create(:genome, accession_number: accession, status: status,
                    cgview_json_path: File.join(@link, group, accession, "cgview.json.gz"),
                    reference_fasta_path: File.join(@real, group, accession, "#{accession}.fna.gz"))
  end

  it "moves the folder beside the tree, repoints both path spellings and keeps the rows" do
    genome = genome_with_folder("GCF_000208745.1")
    create(:gene, genome: genome)

    moved = suppression.suppress!(genome, reason: "Replaced by GCF_053813885.1", superseded_by: "GCF_053813885.1")

    expect(moved).to eq(1)
    expect(suppression.suppressed_root).to eq(suppressed_root)
    expect(File.exist?(File.join(@real, "plants", "GCF_000208745.1"))).to be(false)
    genome.reload
    expect(genome).to have_attributes(status: "suppressed", message: "Replaced by GCF_053813885.1",
                                      superseded_by: "GCF_053813885.1")
    expect(genome.suppressed_at).to be_present
    expect(genome.cgview_json_path).to eq(File.join(suppressed_root, "plants/GCF_000208745.1/cgview.json.gz"))
    expect(File.read(genome.reference_fasta_path)).to eq("fasta")
    expect(genome.genes.count).to eq(1)

    manifest = CSV.read(suppression.manifest_path, col_sep: "\t", headers: true)
    expect(manifest.map(&:to_h)).to contain_exactly(include(
      "action" => "suppress", "accession" => "GCF_000208745.1", "previous_status" => "complete",
      "from" => File.join(@link, "plants/GCF_000208745.1"), "to" => File.join(suppressed_root, "plants/GCF_000208745.1")
    ))
  end

  it "retires a seeded row that has no folder, and records its status for a restore" do
    genome = create(:genome, status: "reference")

    expect(suppression.suppress!(genome, reason: "Not on the reference list")).to eq(0)

    expect(genome.reload.status).to eq("suppressed")
    expect(suppression.restore!(genome)).to eq("reference")
    expect(genome.reload).to have_attributes(status: "reference", suppressed_at: nil)
  end

  it "finds a folder at the top of the tree with no stored paths" do
    genome = create(:genome, status: "failed")
    FileUtils.mkdir_p(File.join(@real, genome.accession_number))

    expect(suppression.folders(genome)).to eq([ genome.accession_number ])
    suppression.suppress!(genome, reason: "Not on the reference list")
    expect(File.directory?(File.join(suppressed_root, genome.accession_number))).to be(true)
  end

  it "restores the folder, the paths and the previous status" do
    genome = genome_with_folder("GCF_000512975.1")
    suppression.suppress!(genome, reason: "Replaced by GCF_026168435.1", superseded_by: "GCF_026168435.1")

    suppression.restore!(genome.reload)

    genome.reload
    expect(genome).to have_attributes(status: "complete", superseded_by: nil, suppressed_at: nil)
    expect(genome.cgview_json_path).to eq(File.join(@link, "plants/GCF_000512975.1/cgview.json.gz"))
    expect(File.read(genome.reference_fasta_path)).to eq("fasta")
    expect(Dir.exist?(File.join(suppressed_root, "plants", "GCF_000512975.1"))).to be(false)
  end

  it "puts the folder back when the row cannot be saved" do
    genome = genome_with_folder("GCF_000346735.1")
    allow(genome).to receive(:update!).and_raise(ActiveRecord::RecordInvalid)

    expect { suppression.suppress!(genome, reason: "x") }.to raise_error(ActiveRecord::RecordInvalid)

    expect(File.exist?(File.join(@real, "plants", "GCF_000346735.1", "cgview.json.gz"))).to be(true)
    expect(genome.reload.status).to eq("complete")
  end

  it "refuses to overwrite a folder already in the suppressed tree" do
    genome = genome_with_folder("GCF_009389715.1")
    FileUtils.mkdir_p(File.join(suppressed_root, "plants", "GCF_009389715.1"))

    expect { suppression.suppress!(genome, reason: "x") }.to raise_error(ArgumentError, /already exists/)
    expect(genome.reload.status).to eq("complete")
  end

  describe ".retire_superseded_by" do
    it "retires the complete genomes waiting on the new build and leaves others alone" do
      waiting = genome_with_folder("GCF_000816755.2")
      waiting.update!(superseded_by: "GCF_059453495.1")
      other = genome_with_folder("GCF_023119035.1")
      replacement = create(:genome, accession_number: "GCF_059453495.1")
      allow(described_class).to receive(:default).and_return(suppression)

      described_class.retire_superseded_by(replacement)

      expect(waiting.reload).to have_attributes(status: "suppressed", message: "Replaced by GCF_059453495.1")
      expect(other.reload.status).to eq("complete")
    end

    it "logs a failed move instead of raising into the build" do
      waiting = create(:genome, superseded_by: "GCF_059453495.1")
      replacement = create(:genome, accession_number: "GCF_059453495.1")
      allow(described_class).to receive(:default).and_return(suppression)
      allow(suppression).to receive(:suppress!).and_raise(Errno::EACCES)
      allow(Rails.logger).to receive(:warn)

      expect { described_class.retire_superseded_by(replacement) }.not_to raise_error
      expect(Rails.logger).to have_received(:warn).with(/#{waiting.accession_number}/)
    end
  end
end
