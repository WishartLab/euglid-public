# Read-only audit of one genome's reference annotation: whether its `genes`
# rows are one per locus on the genome's own contigs, whether each coding row
# describes the locus's representative transcript, how much of the
# protein-coding set carries UniProt function, and which backfills have run.
#
# Every count is computed in Postgres through the genome_id indexes, one
# genome at a time, so `rake genomes:annotation_audit` can walk the whole
# collection without loading rows into Ruby. Nothing is written.
#
# Definitions:
#   locus            one (GeneID, contig) pair. A gene in the X/Y
#                    pseudoautosomal regions is two loci.
#   off assembly     a row whose contig is not one of the genome's `chromosomes`
#                    (a T2T, alt-locus or patch sequence the build pulled in).
#   coding           gene_type or biotype_family PROTEIN_CODING; counted per
#                    GeneID, so a duplicated or two-contig gene counts once.
#   not representative
#                    a coding row whose transcript differs from the one the
#                    GFF3 pass marked representative for that GeneID and
#                    contig (MANE Select > RefSeq Select > longest CDS).
class GenomeAnnotationAudit
  # TSV column order. The backfill columns come first so a row reads as
  # "what has run", then "what the rows look like".
  COLUMNS = %w[
    accession name status
    chromosome_rows named_chromosomes assembly_metadata transcripts gene_loci_rows annotation_refreshed
    reference_integrity reference_integrity_reason expected_nuclear_chromosomes nuclear_chromosome_rows placed_length expected_placed_length
    map_file similarity_file signature_file
    gene_rows loci duplicate_loci duplicate_rows no_contig_rows off_assembly_rows
    genes_off_assembly_only genes_on_several_contigs
    coding_genes coding_with_uniprot coding_with_go coding_with_domains coding_with_pfam
    coding_rows_not_representative coding_rows_no_representative
  ].freeze

  # A jsonb list column holds '[]' when the build had nothing, '{}' when the
  # row predates the build writing it, and occasionally JSON null.
  def self.nonempty(column)
    "COALESCE(#{column}, '[]'::jsonb) NOT IN ('[]'::jsonb, '{}'::jsonb, 'null'::jsonb)"
  end

  ROWS_SQL = <<~SQL.freeze
    WITH r AS (
      SELECT g.gene_id, g.chromosome_accession, g.transcript_accession,
             (g.gene_type = 'PROTEIN_CODING' OR g.biotype_family = 'PROTEIN_CODING') AS coding,
             NULLIF(g.uniprot_accession, '') IS NOT NULL                             AS uniprot,
             (#{nonempty('g.go_biological_processes')}
              OR #{nonempty('g.go_molecular_functions')}
              OR #{nonempty('g.go_cellular_components')})                            AS go,
             #{nonempty('g.domains')}                                                AS domains,
             COALESCE(cardinality(g.pfam_ids), 0) > 0                                AS pfam,
             c.id IS NOT NULL                                                         AS on_assembly
      FROM genes g
      LEFT JOIN chromosomes c
             ON c.genome_id = g.genome_id AND c.chr_accession = g.chromosome_accession
      WHERE g.genome_id = :genome_id
    ),
    loci AS (
      SELECT gene_id, chromosome_accession, count(*) AS n
      FROM r GROUP BY gene_id, chromosome_accession
    ),
    per_gene AS (
      SELECT gene_id,
             bool_or(coding) AS coding, bool_or(uniprot) AS uniprot, bool_or(go) AS go,
             bool_or(domains) AS domains, bool_or(pfam) AS pfam,
             count(DISTINCT chromosome_accession) FILTER (WHERE on_assembly) AS contigs_on
      FROM r WHERE gene_id IS NOT NULL GROUP BY gene_id
    ),
    -- Every representative of a locus: a gene NCBI annotates in two parts on
    -- one contig has a representative transcript in each, and the row may
    -- carry either (hamster Cyhr1, dog TLR9 and 19 others on 2026-10-02).
    rep AS (
      SELECT ncbi_gene_id, chromosome_accession,
             array_agg(transcript_accession) FILTER (WHERE transcript_accession IS NOT NULL) AS representatives
      FROM transcripts
      WHERE genome_id = :genome_id AND is_representative
      GROUP BY ncbi_gene_id, chromosome_accession
    ),
    coding_rows AS (
      SELECT r.transcript_accession, rep.representatives
      FROM r
      LEFT JOIN rep ON rep.ncbi_gene_id = r.gene_id::text
                   AND rep.chromosome_accession = r.chromosome_accession
      WHERE r.coding
    )
    SELECT
      (SELECT count(*) FROM r)                                                    AS gene_rows,
      (SELECT count(*) FROM loci)                                                 AS loci,
      (SELECT count(*) FROM loci WHERE n > 1)                                     AS duplicate_loci,
      (SELECT COALESCE(sum(n - 1), 0) FROM loci WHERE n > 1)                      AS duplicate_rows,
      (SELECT count(*) FROM r WHERE chromosome_accession IS NULL)                 AS no_contig_rows,
      (SELECT count(*) FROM r WHERE chromosome_accession IS NOT NULL AND NOT on_assembly) AS off_assembly_rows,
      (SELECT count(*) FROM per_gene WHERE contigs_on = 0)                        AS genes_off_assembly_only,
      (SELECT count(*) FROM per_gene WHERE contigs_on > 1)                        AS genes_on_several_contigs,
      (SELECT count(*) FROM per_gene WHERE coding)                                AS coding_genes,
      (SELECT count(*) FROM per_gene WHERE coding AND uniprot)                    AS coding_with_uniprot,
      (SELECT count(*) FROM per_gene WHERE coding AND go)                         AS coding_with_go,
      (SELECT count(*) FROM per_gene WHERE coding AND domains)                    AS coding_with_domains,
      (SELECT count(*) FROM per_gene WHERE coding AND pfam)                       AS coding_with_pfam,
      (SELECT count(*) FROM coding_rows
        WHERE representatives IS NOT NULL AND transcript_accession IS NOT NULL
          AND NOT (transcript_accession = ANY (representatives)))                 AS coding_rows_not_representative,
      (SELECT count(*) FROM coding_rows WHERE representatives IS NULL)            AS coding_rows_no_representative
  SQL

  BACKFILL_SQL = <<~SQL.freeze
    SELECT
      (SELECT count(*) FROM chromosomes WHERE genome_id = :genome_id)                 AS chromosome_rows,
      (SELECT count(*) FROM chromosomes WHERE genome_id = :genome_id
                                          AND NULLIF(name, '') IS NOT NULL)           AS named_chromosomes,
      (SELECT count(*) FROM transcripts WHERE genome_id = :genome_id)                 AS transcripts,
      (SELECT count(*) FROM genes WHERE genome_id = :genome_id
                                    AND biotype_family IS NOT NULL)                   AS gene_loci_rows
  SQL

  def initialize(genome)
    @genome = genome
  end

  # One row keyed by COLUMNS. Counts are Integers; the three file columns,
  # assembly_metadata and annotation_refreshed are "yes"/"no".
  def call
    row = {
      "accession" => @genome.accession_number,
      "name"      => @genome.genome_name,
      "status"    => @genome.status,
      "assembly_metadata" => yes_no(@genome.assembly_info.present?),
      "annotation_refreshed" => yes_no(@genome.annotation_refreshed_at.present?),
      "map_file"          => yes_no(file?(@genome.cgview_json_path)),
      "similarity_file"   => yes_no(file?(@genome.similarity_tsv_path)),
      "signature_file"    => yes_no(file?(@genome.sourmash_signature_path))
    }
    row.merge!(counts(BACKFILL_SQL)).merge!(counts(ROWS_SQL))
    row.merge!(ReferenceGenomeIntegrity.new(@genome).audit)
    COLUMNS.index_with { |column| row[column] }
  end

  private

  def counts(sql)
    query = ActiveRecord::Base.sanitize_sql_array([ sql, { genome_id: @genome.id } ])
    ActiveRecord::Base.connection.select_one(query, "GenomeAnnotationAudit").transform_values(&:to_i)
  end

  def file?(path)
    path.present? && File.exist?(path.to_s)
  end

  def yes_no(value)
    value ? "yes" : "no"
  end
end
