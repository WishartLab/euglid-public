require "rails_helper"
require "json"
require "tmpdir"

# A fresh reference build hands over the whole artifact set; genes and
# transcripts are the gene-record pass's and go through GeneRecordIngester and
# TranscriptArtifactIngester.
RSpec.describe PipelineArtifactIngester do
  it "fails before persistence when the chromosome handoff is missing" do
    Dir.mktmpdir do |dir|
      summary = File.join(dir, "genome_summary.json")
      File.write(summary, { accession_number: "GCF_000146045.2" }.to_json)
      ingester = described_class.new("accession" => "GCF_000146045.2", "artifacts" => { "genome_summary_json" => summary })
      expect { ingester.ingest! }.to raise_error(ReferenceGenomeIntegrity::Invalid, /missing chromosomes_jsonl/)
      expect(Genome.find_by(accession_number: "GCF_000146045.2")).to be_nil
      expect(File.exist?(summary)).to be(true)
    end
  end

  it "ingests a reference build: one gene row per locus, transcripts linked to them" do
    Dir.mktmpdir do |dir|
      summary = File.join(dir, "genome_summary.json")
      fasta = File.join(dir, "reference.fna")
      File.write(fasta, ">NC_001134.8\n" + "A" * 813_184 + "\n")
      File.write(fasta + ".fai", "NC_001134.8\t813184\t13\t813184\t813185\n")
      map = File.join(dir, "cgview.json")
      File.write(map, { cgview: { sequence: { contigs: [ { name: "NC_001134.8", length: 813_184 } ] } } }.to_json)
      File.write(summary, { accession_number: "GCF_000146045.2", genome_name: "Saccharomyces cerevisiae S288C",
                            genes: 6477, protein_coding: 6021, taxonomy: {},
                            reference_fasta_path: fasta, reference_fai_path: fasta + ".fai", cgview_json_path: map,
                            assembly_info: { reference_sequences: { schema_version: 1, sequences: [
                              { accession: "NC_001134.8", aliases: [ "NC_001134.8" ], length: 813_184 }
                            ] } } }.to_json)
      chromosomes = File.join(dir, "chromosomes.jsonl")
      File.write(chromosomes, { chr_accession: "NC_001134.8", sequence_length: 813_184, name: "II" }.to_json + "\n")
      genes = write_gene_records(dir, gene_record_fixture)
      transcripts = File.join(dir, "transcripts.jsonl")
      FileUtils.cp(Rails.root.join("spec", "fixtures", "gene_records", "transcripts.jsonl"), transcripts)
      allow(GenomeSuppression).to receive(:retire_superseded_by).and_call_original
      previous = create(:genome, accession_number: "GCF_000146045.2")
      stale = create(:chromosome, genome: previous, chr_accession: "OLD_ALIAS.1", sequence_length: 12)

      genome = described_class.new(
        "accession" => "GCF_000146045.2",
        "artifacts" => { "genome_summary_json" => summary, "chromosomes_jsonl" => chromosomes,
                         "genes_jsonl" => genes, "transcripts_jsonl" => transcripts }
      ).ingest!

      expect(genome.status).to eq("complete")
      expect(stale.reload.genome_id).to be_nil
      expect(genome.chromosomes.pluck(:chr_accession)).to eq([ "NC_001134.8" ])
      expect(GenomeSuppression).to have_received(:retire_superseded_by).with(genome)
      expect(genome.genes.pluck(:gene_id)).to contain_exactly(852_166, 852_276)
      sla1 = genome.genes.find_by(gene_id: 852_276)
      expect(sla1.transcripts.pluck(:transcript_accession)).to eq([ "NM_001178247.1" ])
      expect(genome.transcripts.where(gene_id: nil)).to be_empty
      expect([ summary, chromosomes, genes, transcripts ].none? { |path| File.exist?(path) }).to be(true)
    end
  end
end

RSpec.describe PipelineArtifactIngester, "assembly metadata" do
  let(:genome) { create(:genome) }

  it "copies the sequence-report columns from chromosomes.jsonl onto the rows" do
    Dir.mktmpdir do |dir|
      path = File.join(dir, "chromosomes.jsonl")
      File.write(path, [
        { chr_accession: "NC_001224.1", sequence_length: 85_779, adenine_count: 1, cytosine_count: 1,
          thymine_count: 1, guanine_count: 1, name: "MT", ucsc_name: "chrM", genbank_accession: "KP263414.1",
          role: "assembled-molecule", assembly_unit: "non-nuclear", molecule_type: "Mitochondrion", meta: {} },
        { chr_accession: "NC_001133.9", sequence_length: 230_218, meta: {} }
      ].map(&:to_json).join("\n") + "\n")
      ingester = described_class.new("artifacts" => { "chromosomes_jsonl" => path })

      expect(ingester.send(:ingest_chromosomes!, genome)).to eq(2)

      mt = genome.chromosomes.find_by(chr_accession: "NC_001224.1")
      expect(mt).to have_attributes(name: "MT", ucsc_name: "chrM", genbank_accession: "KP263414.1",
                                    role: "assembled-molecule", assembly_unit: "non-nuclear",
                                    molecule_type: "Mitochondrion")
      expect(genome.chromosomes.find_by(chr_accession: "NC_001133.9").name).to be_nil
    end
  end

  it "records the assembly blocks and annotation release from genome_summary.json" do
    ingester = described_class.new("artifacts" => {})
    genome = ingester.send(:upsert_genome!, "GCF_META_TEST.1", {
      "genome_name" => "R64",
      "assembly_stats" => { "scaffold_n50" => 924_431 },
      "assembly_info" => { "submitter" => "SGD" },
      "annotation_info" => { "name" => "SGD R64-5-1" },
      "annotation_release" => "SGD R64-5-1",
      "taxonomy" => {}
    })
    expect(genome.reload).to have_attributes(
      assembly_stats: { "scaffold_n50" => 924_431 },
      assembly_info: { "submitter" => "SGD" },
      annotation_info: { "name" => "SGD R64-5-1" },
      annotation_release: "SGD R64-5-1"
    )
  end
end
