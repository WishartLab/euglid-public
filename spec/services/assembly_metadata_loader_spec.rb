require "rails_helper"

RSpec.describe AssemblyMetadataLoader do
  let(:genome) { create(:genome, accession_number: "GCF_000146045.2", paired_accession: "GCA_000146045.2") }
  let!(:chr_i)  { create(:chromosome, genome: genome, chr_accession: "NC_001133.9") }
  let!(:chr_mt) { create(:chromosome, genome: genome, chr_accession: "NC_001224.1") }
  let!(:orphan) { create(:chromosome, genome: genome, chr_accession: "NW_UNKNOWN.1") }

  # The shape bioservice/pipelines/assembly_metadata.py returns.
  def bioservice_result(chromosomes:, genome_meta: nil, source: "GCF_000146045.2")
    {
      "success" => true,
      "source_accession" => source,
      "genome" => genome_meta || {
        "assembly_stats" => { "scaffold_n50" => 924_431, "total_number_of_chromosomes" => 16 },
        "assembly_info" => { "assembly_name" => "R64", "submitter" => "Saccharomyces Genome Database" },
        "annotation_info" => { "name" => "SGD R64-5-1", "provider" => "SGD" },
        "annotation_release" => "SGD R64-5-1"
      },
      "chromosomes" => chromosomes,
      "stats" => { "report_rows" => 17, "matched" => chromosomes.size }
    }
  end

  let(:rows) do
    [
      { "chr_accession" => "NC_001133.9", "genbank_accession" => "BK006935.2", "name" => "I",
        "ucsc_name" => "chrI", "role" => "assembled-molecule", "assembly_unit" => "Primary Assembly",
        "molecule_type" => "Chromosome", "length" => 230_218, "sort_order" => 1 },
      # Matched through the GenBank accession only: the RefSeq id is absent.
      { "chr_accession" => nil, "genbank_accession" => "NC_001224.1", "name" => "MT",
        "ucsc_name" => "chrM", "role" => "assembled-molecule", "assembly_unit" => "non-nuclear",
        "molecule_type" => "Mitochondrion", "length" => 85_779, "sort_order" => 17 }
    ]
  end

  it "posts the persisted contigs and records genome and chromosome metadata" do
    expect(BioServiceClient).to receive(:post) do |path, payload, **|
      expect(path).to eq("/process/assembly-metadata")
      expect(payload[:accession]).to eq("GCF_000146045.2")
      expect(payload[:paired_accession]).to eq("GCA_000146045.2")
      expect(payload[:chromosome_accessions]).to contain_exactly("NC_001133.9", "NC_001224.1", "NW_UNKNOWN.1")
      expect(payload[:report_progress]).to be(false)
      bioservice_result(chromosomes: rows)
    end

    result = described_class.call(genome)

    expect(result.chromosomes_updated).to eq(2)
    expect(result.chromosomes_unmatched).to eq([ "NW_UNKNOWN.1" ])
    expect(result.annotation_release).to eq("SGD R64-5-1")
    expect(result.source_accession).to eq("GCF_000146045.2")

    genome.reload
    expect(genome.assembly_stats).to eq("scaffold_n50" => 924_431, "total_number_of_chromosomes" => 16)
    expect(genome.assembly_info["submitter"]).to eq("Saccharomyces Genome Database")
    expect(genome.annotation_info["provider"]).to eq("SGD")
    expect(genome.annotation_release).to eq("SGD R64-5-1")
    expect(genome).to be_assembly_metadata

    expect(chr_i.reload).to have_attributes(name: "I", ucsc_name: "chrI", genbank_accession: "BK006935.2",
                                            role: "assembled-molecule", assembly_unit: "Primary Assembly",
                                            molecule_type: "Chromosome")
    expect(chr_mt.reload).to have_attributes(name: "MT", ucsc_name: "chrM", molecule_type: "Mitochondrion")
    expect(orphan.reload.name).to be_nil
  end

  it "marks a genome fetched even when the report carried no blocks" do
    allow(BioServiceClient).to receive(:post).and_return(
      bioservice_result(chromosomes: [], genome_meta: {
        "assembly_stats" => {}, "assembly_info" => {}, "annotation_info" => {}, "annotation_release" => nil
      })
    )
    result = described_class.call(genome)
    expect(result.chromosomes_updated).to eq(0)
    expect(genome.reload.assembly_stats).to eq({})
    expect(genome.annotation_release).to be_nil
    expect(genome).to be_assembly_metadata
  end

  it "repairs authoritative summary columns without assigning the genes association or hiding conflicting lengths" do
    chr_i.update!(sequence_length: 99)
    chr_mt.update!(sequence_length: nil)
    allow(BioServiceClient).to receive(:post).and_return(bioservice_result(chromosomes: rows, genome_meta: {
      "species" => "Saccharomyces cerevisiae", "common_name" => "baker's yeast", "genes" => 6477,
      "protein_coding" => 6021, "chromosome_count" => 16, "sequence_length" => 12071326
    }))
    described_class.call(genome)
    expect(genome.reload.read_attribute(:genes)).to eq(6477)
    expect(genome).to have_attributes(species: "Saccharomyces cerevisiae", protein_coding: 6021, chromosome_count: 16)
    expect(chr_i.reload.sequence_length).to eq(99)
    expect(chr_mt.reload.sequence_length).to eq(85_779)
  end

  it "does not blank a name the report no longer carries" do
    chr_i.update!(name: "I", ucsc_name: "chrI")
    allow(BioServiceClient).to receive(:post).and_return(
      bioservice_result(chromosomes: [ { "chr_accession" => "NC_001133.9", "name" => nil, "ucsc_name" => nil,
                                         "molecule_type" => "Chromosome" } ])
    )
    described_class.call(genome)
    expect(chr_i.reload).to have_attributes(name: "I", ucsc_name: "chrI", molecule_type: "Chromosome")
  end

  it "raises on a bioservice failure and leaves the rows untouched" do
    allow(BioServiceClient).to receive(:post).and_return("success" => false, "error" => "NCBI has no assembly report for GCF_000146045.2")
    expect { described_class.call(genome) }.to raise_error(/no assembly report/)
    expect(genome.reload.assembly_stats).to be_nil
    expect(chr_i.reload.name).to be_nil
  end

  it "refuses a genome with no persisted chromosomes" do
    bare = create(:genome)
    expect(BioServiceClient).not_to receive(:post)
    expect { described_class.call(bare) }.to raise_error(ArgumentError, /no persisted chromosomes/)
  end
end
