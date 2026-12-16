# The gene-record pass's genes.jsonl, for specs that ingest it.
#
# spec/fixtures/gene_records/genes.jsonl is two real records from the yeast pass
# (a tRNA and SLA1 on NC_001134.8), byte-identical to the bioservice's copy; its
# test asserts the keys still match what the builder emits.
module GeneRecordArtifacts
  FIXTURE = Rails.root.join("spec", "fixtures", "gene_records", "genes.jsonl")

  def gene_record_fixture
    FIXTURE.read.each_line.map { |line| JSON.parse(line) }
  end

  # A copy of the SLA1 record with `overrides` applied, for building loci the
  # fixture does not have (another contig, another GeneID).
  def gene_record(**overrides)
    gene_record_fixture.find { |r| r["symbol"] == "SLA1" }.merge(overrides.transform_keys(&:to_s))
  end

  def write_gene_records(dir, records, name: "genes.jsonl")
    path = File.join(dir, name)
    File.write(path, records.map { |r| JSON.generate(r) }.join("\n") + "\n")
    path
  end

  # Production held duplicate gene rows for one locus until the unique index on
  # (genome_id, chromosome_accession, gene_id) replaced them. Code written to
  # tolerate them keeps its specs by dropping that index for one example; the
  # example's transaction rolls the DDL back.
  def allow_duplicate_gene_rows!
    ActiveRecord::Base.connection.remove_index(:genes, name: "index_genes_on_genome_contig_gene_id")
  end
end

RSpec.configure { |config| config.include GeneRecordArtifacts }
