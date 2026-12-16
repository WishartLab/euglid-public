require "rails_helper"
require "tmpdir"

# pipeline_complete? is the single source of truth for "is this genome done":
# status == "complete" + at least one chromosome row + at least one gene row +
# all three artifact files present on disk. No per-stage status is consulted.
RSpec.describe Genome do
  describe "#pipeline_complete?" do
    # A genome with one chromosome row, one gene row, and three real artifact
    # files on disk under `dir`.
    def build_complete_genome(dir, status: "complete")
      files = %i[cgview_json_path similarity_tsv_path sourmash_signature_path].index_with do |attr|
        path = File.join(dir, "#{attr}.bin")
        File.write(path, "x")
        path
      end
      genome = create(:genome, status: status, **files)
      genome.chromosomes.create!(chr_accession: "NC_#{genome.id}.1", sequence_length: 100)
      create(:gene, genome: genome)
      genome
    end

    it "is true when status is complete and the rows + all files are present" do
      Dir.mktmpdir { |dir| expect(build_complete_genome(dir)).to be_pipeline_complete }
    end

    it "is false when status is not complete" do
      Dir.mktmpdir { |dir| expect(build_complete_genome(dir, status: "failed")).not_to be_pipeline_complete }
    end

    it "is false when there are no chromosome rows" do
      Dir.mktmpdir do |dir|
        genome = build_complete_genome(dir)
        genome.chromosomes.delete_all
        expect(genome.reload).not_to be_pipeline_complete
      end
    end

    it "is false when there are no gene rows" do
      Dir.mktmpdir do |dir|
        genome = build_complete_genome(dir)
        genome.genes.delete_all
        expect(genome.reload).not_to be_pipeline_complete
      end
    end

    it "is false when an artifact file is missing on disk" do
      Dir.mktmpdir do |dir|
        genome = build_complete_genome(dir)
        File.delete(genome.sourmash_signature_path)
        expect(genome).not_to be_pipeline_complete
      end
    end

    it "is false when an artifact path column is blank" do
      Dir.mktmpdir do |dir|
        genome = build_complete_genome(dir)
        genome.update_column(:sourmash_signature_path, nil)
        expect(genome).not_to be_pipeline_complete
      end
    end
  end
end
