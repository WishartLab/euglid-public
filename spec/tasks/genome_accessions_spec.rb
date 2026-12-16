require "rails_helper"
require "rake"
require "tmpdir"

# Exercises the DB and filesystem helpers behind genomes:rebuild_accession_plan
# (lib/tasks/genome_accessions.rake, loaded as top-level methods). The rebuild
# itself is the reference pipeline's own code and is not run here.
RSpec.describe "genomes:rebuild_accession_plan helpers" do
  before(:all) do
    Rails.application.load_tasks unless Rake::Task.task_defined?("genomes:rebuild_accession_plan")
  end

  describe "#purge_stale_accession_rows!" do
    # The genome has already been renamed: `current` is what the row holds now,
    # `retired` is the accession its existing rows were built under.
    let(:genome)  { create(:genome) }
    let(:current) { genome.accession_number }
    let(:retired) { "GCF_000003025.6" }

    it "removes rows stamped with another accession or none, and keeps the current accession's" do
      old_chr  = create(:chromosome, genome: genome, genome_accession: retired)
      null_chr = create(:chromosome, genome: genome, genome_accession: nil)
      new_chr  = create(:chromosome, genome: genome, genome_accession: current)
      old_gene = create(:gene, genome: genome, chromosome: old_chr, genome_accession: retired)
      new_gene = create(:gene, genome: genome, chromosome: new_chr, genome_accession: current)
      old_tx   = create(:transcript, genome: genome, gene: old_gene, genome_accession: retired)
      new_tx   = create(:transcript, genome: genome, gene: new_gene, genome_accession: current)
      elsewhere = create(:chromosome, genome_accession: retired) # another genome's row

      counts = purge_stale_accession_rows!(genome)

      expect(counts).to eq(transcripts: 1, genes: 1, chromosomes: 2)
      expect(Chromosome.where(id: [ old_chr.id, null_chr.id ])).to be_empty
      expect(Gene.exists?(old_gene.id)).to be(false)
      expect(Transcript.exists?(old_tx.id)).to be(false)
      expect(Chromosome.exists?(new_chr.id)).to be(true)
      expect(Gene.exists?(new_gene.id)).to be(true)
      expect(Transcript.exists?(new_tx.id)).to be(true)
      expect(Chromosome.exists?(elsewhere.id)).to be(true)
    end

    it "is a no-op once only current-accession rows remain" do
      create(:chromosome, genome: genome, genome_accession: current)
      expect(purge_stale_accession_rows!(genome)).to eq(transcripts: 0, genes: 0, chromosomes: 0)
    end

    it "rolls the whole purge back when alleles still reference a stale chromosome" do
      old_chr  = create(:chromosome, genome: genome, genome_accession: retired)
      old_gene = create(:gene, genome: genome, chromosome: old_chr, genome_accession: retired)
      Allele.create!(genome: genome, chromosome: old_chr,
                     assembly_accession: retired, chromosome_accession: old_chr.chr_accession,
                     pos: 100, end_pos: 100, ref: "A", alt: "G", allele_hash: SecureRandom.hex(8),
                     variant_class: Allele::SNV)

      expect { purge_stale_accession_rows!(genome) }.to raise_error(ActiveRecord::InvalidForeignKey)
      expect(Gene.exists?(old_gene.id)).to be(true)
      expect(Chromosome.exists?(old_chr.id)).to be(true)
    end
  end

  describe "#retired_accession_paths" do
    around do |example|
      Dir.mktmpdir do |dir|
        @data = Pathname.new(dir)
        saved = ENV.values_at("GENOMES_DIR", "DATA_DIR")
        ENV["GENOMES_DIR"] = @data.join("genomes").to_s
        ENV["DATA_DIR"]    = @data.to_s
        begin
          example.run
        ensure
          ENV["GENOMES_DIR"], ENV["DATA_DIR"] = saved
        end
      end
    end

    it "finds the accession's directory in any taxonomy group, the flat layout, and the legacy similarity file" do
      grouped = @data.join("genomes", "other_mammals", "GCF_000003025.6")
      flat    = @data.join("genomes", "GCF_000003025.6")
      legacy  = @data.join("similarity_data", "GCF_000003025.6_similarity.tsv")
      successor = @data.join("genomes", "other_mammals", "GCF_054392235.1")
      [ grouped, flat, legacy.dirname, successor ].each { |d| FileUtils.mkdir_p(d) }
      FileUtils.touch(legacy)

      expect(retired_accession_paths("GCF_000003025.6")).to match_array([ flat, grouped, legacy ])
    end

    it "returns nothing when the accession left no files" do
      FileUtils.mkdir_p(@data.join("genomes", "other"))
      expect(retired_accession_paths("GCF_000003025.6")).to eq([])
    end

    it "refuses anything that is not an assembly accession, since the result is removed" do
      [ "", nil, "*", "../GCF_000003025.6", "GCF_000003025" ].each do |bad|
        expect { retired_accession_paths(bad) }.to raise_error(ArgumentError)
      end
    end
  end
end
