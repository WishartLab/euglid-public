require "rails_helper"
require "tempfile"

# Exercises the pure-DB repair helpers defined in lib/tasks/genomes.rake
# (loaded as top-level methods). The bioservice-backed paths (sourmash /
# full rebuild) are covered by their own pipeline code and are not run here.
RSpec.describe "genomes:repair_missing_data helpers" do
  before(:all) do
    Rails.application.load_tasks unless defined?(@genome_tasks_loaded) && @genome_tasks_loaded
    @genome_tasks_loaded = true
  end

  describe "#build_sourmash_signature!" do
    it "sketches from the reference FASTA and records both signatures" do
      genome = create(:genome, reference_fasta_path: "/data/genomes/fungi/GCA_X.1/GCA_X.1.fna.gz",
                               paired_accession: "GCF_X.1", sourmash_signature_path: "/old/genome.sig")
      sent = nil
      allow(BioServiceClient).to receive(:post) do |path, payload, url:|
        sent = [ path, payload ]
        { "success" => true, "signature_path" => "/data/genomes/fungi/GCA_X.1/genome.sig",
          "proteome_signature_path" => "/data/genomes/fungi/GCA_X.1/proteome.sig" }
      end

      expect(build_sourmash_signature!(genome)).to eq(ok: true)
      expect(sent.first).to eq("/process/sourmash-signature")
      expect(sent.last).to include(accession: genome.accession_number, paired_accession: "GCF_X.1",
                                   reference_fasta_path: "/data/genomes/fungi/GCA_X.1/GCA_X.1.fna.gz", force: false)
      expect(genome.reload).to have_attributes(sourmash_signature_path: "/data/genomes/fungi/GCA_X.1/genome.sig",
                                               proteome_signature_path: "/data/genomes/fungi/GCA_X.1/proteome.sig")
    end

    it "keeps a rebuilt genome.sig when only the proteins failed" do
      genome = create(:genome, reference_fasta_path: "/data/x.fna.gz", sourmash_signature_path: "/old/genome.sig")
      allow(BioServiceClient).to receive(:post).and_return(
        "success" => false, "signature_path" => "/data/genome.sig", "error" => "proteome: no protein FASTA")

      expect(build_sourmash_signature!(genome)).to eq(ok: false, error: "proteome: no protein FASTA")
      expect(genome.reload).to have_attributes(sourmash_signature_path: "/data/genome.sig", proteome_signature_path: nil)
    end
  end

  describe "#apply_gene_counts!" do
    it "recomputes the five gene-count columns from the stored Gene rows" do
      genome = create(:genome, protein_coding: nil, non_coding: nil,
                               pseudogene: nil, other_genes: nil)
      create(:gene, genome: genome, gene_type: "protein_coding")
      create(:gene, genome: genome, gene_type: "protein_coding")
      create(:gene, genome: genome, gene_type: "tRNA")
      create(:gene, genome: genome, gene_type: "pseudogene")
      create(:gene, genome: genome, gene_type: "something_else")

      counts = apply_gene_counts!(genome)

      expect(counts).to include(genes: 5, protein_coding: 2, non_coding: 1,
                                pseudogene: 1, other_genes: 1)
      genome.reload
      expect(genome.read_attribute(:genes)).to eq(5)
      expect(genome.protein_coding).to eq(2)
      expect(genome.non_coding).to eq(1)
      expect(genome.pseudogene).to eq(1)
      expect(genome.other_genes).to eq(1)
    end

    it "is idempotent across re-runs" do
      genome = create(:genome)
      create(:gene, genome: genome, gene_type: "protein_coding")

      apply_gene_counts!(genome)
      expect { apply_gene_counts!(genome) }
        .not_to change { genome.reload.protein_coding }
    end
  end

  describe "#ncbi_gene_counts_for" do
    it "maps NCBI annotation_info.stats.gene_counts onto the Genome columns" do
      summary = {
        "reports" => [
          { "annotation_info" => { "stats" => { "gene_counts" => {
            "total" => 59792, "protein_coding" => 20076, "non_coding" => 22235,
            "pseudogene" => 17070, "other" => 411
          } } } }
        ]
      }
      allow(BioServiceClient).to receive(:get)
        .with("/accession/GCF_000001405.40/summary").and_return(summary)

      expect(ncbi_gene_counts_for("GCF_000001405.40")).to eq(
        genes: 59792, protein_coding: 20076, non_coding: 22235,
        pseudogene: 17070, other_genes: 411
      )
    end

    it "returns nil when the assembly has no annotation stats" do
      allow(BioServiceClient).to receive(:get).and_return("reports" => [ {} ])
      expect(ncbi_gene_counts_for("GCA_NOANNOT.1")).to be_nil
    end

    it "returns nil (and does not raise) when the bioservice errors" do
      allow(BioServiceClient).to receive(:get)
        .and_raise(BioServiceClient::Error.new("HTTP 502"))
      expect(ncbi_gene_counts_for("GCF_BOOM.1")).to be_nil
    end
  end

  describe "#gene_counts_changed?" do
    it "detects when any count column differs from the desired counts" do
      genome = create(:genome, protein_coding: 20076, non_coding: 22235,
                               pseudogene: 0, other_genes: 411)
      genome.update_column(:genes, 42_311)
      desired = { genes: 59792, protein_coding: 20076, non_coding: 22235,
                  pseudogene: 17070, other_genes: 411 }

      expect(gene_counts_changed?(genome, desired)).to be(true)
    end

    it "is false when all count columns already match" do
      genome = create(:genome, protein_coding: 20076, non_coding: 22235,
                               pseudogene: 17070, other_genes: 411)
      genome.update_column(:genes, 59792)
      desired = { genes: 59792, protein_coding: 20076, non_coding: 22235,
                  pseudogene: 17070, other_genes: 411 }

      expect(gene_counts_changed?(genome, desired)).to be(false)
    end
  end

  describe "#genome_repair_status" do
    it "flags missing artifacts, present artifacts, and blank gene counts" do
      file = Tempfile.new([ "similarity", ".tsv" ])
      file.write("x")
      file.close

      genome = create(:genome, similarity_tsv_path: file.path,
                               cgview_json_path: "/nonexistent/cgview.json.gz",
                               sourmash_signature_path: nil,
                               busco_score: nil,
                               protein_coding: nil)

      st = genome_repair_status(genome)

      expect(st[:similarity_present]).to be(true)
      expect(st[:cgview_present]).to be(false)
      expect(st[:sourmash_present]).to be(false)
      expect(st[:busco_blank]).to be(true)
      expect(st[:gene_counts_blank]).to be(true)
      expect(st[:has_genes]).to be(false)
    ensure
      file&.unlink
    end
  end

  describe "#build_reference_artifacts!" do
    it "stores only the three verified paths without touching chromosome or gene rows" do
      files = 3.times.map do |index|
        Tempfile.new([ "reference-artifact-#{index}", ".dat" ]).tap do |file|
          file.write("artifact")
          file.close
        end
      end
      genome = create(:genome, paired_accession: "GCA_TESTPAIR.1")
      chromosome = Chromosome.create!(
        genome: genome,
        genome_accession: genome.accession_number,
        chr_accession: "NC_ARTIFACT_TEST.1",
        # `sequence` was dropped by 20260721140000 (it held ~266 GB of compressed
        # nucleotide data); this row exists only so the assertions below can show
        # build_reference_artifacts! leaves chromosome and gene rows alone.
        sequence_length: 4
      )
      gene = create(:gene, genome: genome, chromosome: chromosome)
      before_genome_attributes = genome.attributes.except(
        "cgview_json_path", "similarity_tsv_path", "sourmash_signature_path", "updated_at"
      )

      allow(BioServiceClient).to receive(:post).and_return(
        "success" => true,
        "artifacts" => {
          "cgview_json_path" => files[0].path,
          "similarity_tsv_path" => files[1].path,
          "sourmash_signature_path" => files[2].path
        }
      )

      paths = build_reference_artifacts!(genome)

      expect(paths.values).to eq(files.map(&:path))
      expect(BioServiceClient).to have_received(:post).with(
        "/process/reference-genome",
        hash_including(
          accession: genome.accession_number,
          paired_accession: "GCA_TESTPAIR.1",
          artifacts_only: true
        ),
        url: BioServiceClient.pipeline_url
      )
      expect(genome.reload.attributes.except(
        "cgview_json_path", "similarity_tsv_path", "sourmash_signature_path", "updated_at"
      )).to eq(before_genome_attributes)
      expect(Chromosome.where(id: chromosome.id).count).to eq(1)
      expect(Gene.where(id: gene.id).count).to eq(1)
    ensure
      files&.each(&:unlink)
    end

    it "does not update any path when one returned artifact is unreadable" do
      files = 2.times.map do |index|
        Tempfile.new([ "reference-artifact-failure-#{index}", ".dat" ]).tap(&:close)
      end
      genome = create(
        :genome,
        cgview_json_path: "old-cgview",
        similarity_tsv_path: "old-similarity",
        sourmash_signature_path: "old-sourmash"
      )
      original_paths = genome.attributes.slice(*REFERENCE_ARTIFACT_COLUMNS.map(&:to_s))

      allow(BioServiceClient).to receive(:post).and_return(
        "success" => true,
        "artifacts" => {
          "cgview_json_path" => files[0].path,
          "similarity_tsv_path" => "/missing/similarity.tsv",
          "sourmash_signature_path" => files[1].path
        }
      )

      expect { build_reference_artifacts!(genome) }
        .to raise_error(RuntimeError, /similarity_tsv_path/)
      expect(genome.reload.attributes.slice(*REFERENCE_ARTIFACT_COLUMNS.map(&:to_s)))
        .to eq(original_paths)
    ensure
      files&.each(&:unlink)
    end
  end

  describe "#build_reference_artifacts_concurrently" do
    it "processes every genome and reports per-genome failures without stopping other workers" do
      genomes = [
        instance_double(Genome, accession_number: "GCF_FAST001.1"),
        instance_double(Genome, accession_number: "GCF_FAIL002.1"),
        instance_double(Genome, accession_number: "GCF_FAST003.1")
      ]
      allow(self).to receive(:build_reference_artifacts!) do |genome|
        raise "expected failure" if genome.accession_number == "GCF_FAIL002.1"

        {}
      end

      outcomes = build_reference_artifacts_concurrently(genomes, parallel: 2)

      expect(outcomes.count(:built)).to eq(2)
      expect(outcomes.count(:failed)).to eq(1)
      expect(self).to have_received(:build_reference_artifacts!).exactly(3).times
    end

    it "formats elapsed durations for progress output" do
      expect(format_elapsed(65)).to eq("1m 05s")
      expect(format_elapsed(3_661)).to eq("1h 01m 01s")
    end
  end

  describe "#rename_genome_accession!" do
    it "renames the genome and cascades to its chromosomes and genes" do
      genome = create(:genome, accession_number: "GCF_OLD00001.1")
      chrom  = Chromosome.create!(genome: genome, genome_accession: genome.accession_number,
                                  chr_accession: "NC_REPAIR1.1")
      gene   = create(:gene, genome: genome, genome_accession: genome.accession_number)

      result = rename_genome_accession!(genome, "GCF_NEW00001.2", dry_run: false)

      expect(result).to eq(:renamed)
      expect(genome.reload.accession_number).to eq("GCF_NEW00001.2")
      expect(chrom.reload.genome_accession).to eq("GCF_NEW00001.2")
      expect(gene.reload.genome_accession).to eq("GCF_NEW00001.2")
    end

    it "refuses to rename when another genome already holds the current accession" do
      genome = create(:genome, accession_number: "GCF_OLD00002.1")
      create(:genome, accession_number: "GCF_TAKEN0002.2")

      expect(rename_genome_accession!(genome, "GCF_TAKEN0002.2", dry_run: false))
        .to eq(:collision)
      expect(genome.reload.accession_number).to eq("GCF_OLD00002.1")
    end

    it "does nothing when the accession is unchanged" do
      genome = create(:genome, accession_number: "GCF_SAME0003.1")
      expect(rename_genome_accession!(genome, "GCF_SAME0003.1", dry_run: false)).to eq(:noop)
    end

    it "does not write in dry-run mode" do
      genome = create(:genome, accession_number: "GCF_DRY0004.1")
      expect(rename_genome_accession!(genome, "GCF_DRY0004.2", dry_run: true)).to eq(:renamed)
      expect(genome.reload.accession_number).to eq("GCF_DRY0004.1")
    end
  end
end
