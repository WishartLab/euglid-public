require "rails_helper"
require "rake"
require "tmpdir"

# genomes:annotation_audit (lib/tasks/genomes.rake): the TSV it writes and the
# collection summary it prints. The per-genome figures are
# GenomeAnnotationAudit's and are specified there.
RSpec.describe "genomes:annotation_audit" do
  before(:all) do
    Rails.application.load_tasks unless Rake::Task.task_defined?("genomes:annotation_audit")
  end

  def audit_row(overrides = {})
    GenomeAnnotationAudit::COLUMNS.index_with { 0 }
                          .merge("accession" => "GCF_TEST.1", "name" => "Test", "status" => "complete",
                                 "assembly_metadata" => "yes", "map_file" => "yes",
                                 "similarity_file" => "yes", "signature_file" => "yes",
                                 "chromosome_rows" => 1, "named_chromosomes" => 1, "transcripts" => 1,
                                 "gene_loci_rows" => 1, "annotation_refreshed" => "yes")
                          .merge(overrides)
  end

  describe "#annotation_audit_summary" do
    it "totals the problems and bands genomes by UniProt coverage" do
      lines = annotation_audit_summary([
        audit_row("duplicate_rows" => 3, "off_assembly_rows" => 10, "coding_genes" => 100,
                  "coding_with_uniprot" => 97, "coding_with_go" => 90),
        audit_row("transcripts" => 0, "map_file" => "no", "coding_genes" => 300, "coding_with_uniprot" => 3,
                  "coding_rows_not_representative" => 120)
      ]).join("\n")

      expect(lines).to include("ANNOTATION AUDIT: 2 genome(s)")
      expect(lines).to include("transcripts 1", "map file 1", "gene loci 0")
      expect(lines).to include("duplicate rows:        3 in 1 genome(s)")
      expect(lines).to include("off-assembly rows:     10 in 1 genome(s)")
      expect(lines).to include("not on the representative transcript: 120 (1 genome(s))")
      expect(lines).to include("protein-coding genes:  400; UniProt 25.0%, GO 22.5%, domains 0.0%")
      expect(lines).to include("<5% 1 · 5-20% 0 · 20-50% 0 · 50-80% 0 · 80-95% 0 · >=95% 1")
    end

    it "prints a dash for a share of nothing" do
      expect(annotation_audit_share(0, 0)).to eq("-")
      expect(annotation_audit_share(1, 3)).to eq("33.3%")
    end
  end

  describe "the task" do
    around do |example|
      Dir.mktmpdir do |dir|
        @out = File.join(dir, "audit.tsv")
        example.run
      end
    end

    after do
      Rake::Task["genomes:annotation_audit"].reenable
      %w[ACCESSION OUT STATUS LIMIT].each { |key| ENV.delete(key) }
    end

    it "writes one TSV row per selected genome and leaves the database alone" do
      genome = create(:genome)
      create(:genome) # not selected
      create(:gene, genome: genome, gene_type: "PROTEIN_CODING", uniprot_accession: "P12345")
      ENV["ACCESSION"] = genome.accession_number
      ENV["OUT"] = @out

      expect {
        expect { Rake::Task["genomes:annotation_audit"].invoke }.to output(/ANNOTATION AUDIT: 1 genome/).to_stdout
      }.not_to change { [ Gene.maximum(:updated_at), Genome.maximum(:updated_at) ] }

      header, *rows = File.readlines(@out, chomp: true).map { |line| line.split("\t", -1) }
      expect(header).to eq(GenomeAnnotationAudit::COLUMNS)
      expect(rows.size).to eq(1)
      record = header.zip(rows.first).to_h
      expect(record).to include("accession" => genome.accession_number, "coding_genes" => "1", "coding_with_uniprot" => "1")
    end
  end
end
