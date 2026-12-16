# Genes in one genome whose identifiers equal a search-box query.
#
# The genome map already holds every gene's symbol, locus tag, Gene ID and
# description and searches them itself as the user types
# (`lib/genome/geneSearch.js`). This answers what the map does not carry:
# synonyms, the RefSeq accessions of every isoform, and UniProt accessions.
# It repeats the exact symbol, locus tag and Gene ID matches so that a map
# built before a gene row changed still finds the gene.
#
# Every predicate is an exact or prefix match on an indexed column, so one
# keystroke costs a few index probes rather than a scan of the genome's rows.
# Results are one per locus (`genome_id, chromosome_accession, gene_id` is
# unique), best match first: a pseudoautosomal gene answers once for X and
# once for Y.
class GeneSearch
  LIMIT = 20
  # RefSeq (NM_007294.4, NP_009225, XM_…, WP_…) or UniProt (P38398, A0A024RBG1)
  # accessions, with or without a version.
  REFSEQ    = /\A[A-Z]{2}_\d+(\.\d+)?\z/
  UNIPROT   = /\A([OPQ]\d[A-Z\d]{3}\d|[A-NR-Z]\d([A-Z][A-Z\d]{2}\d){1,2})(-\d+)?\z/
  GENE_COLUMNS = %i[gene_id symbol name locus_tag chromosome_accession start stop biotype_family gene_type].freeze

  def initialize(genome, query, limit: LIMIT)
    @genome = genome
    @query = query.to_s.strip
    @limit = limit
  end

  def call
    return [] if @query.empty?

    found = {}
    matches.each do |label, scope|
      scope.limit(@limit).pluck(*GENE_COLUMNS, :gene_synonyms).each do |row|
        gene = GENE_COLUMNS.zip(row).to_h
        key = [ gene[:chromosome_accession], gene[:gene_id] ]
        found[key] ||= gene.merge(matched: label.respond_to?(:call) ? label.call(row.last) : label)
      end
      break if found.size >= @limit
    end
    found.values.first(@limit)
  end

  private

  def genes = @genome.genes

  # [label, scope] in the order results should appear.
  def matches
    upper = @query.upcase
    spellings = [ @query, upper, @query.downcase, @query.capitalize ].uniq
    list = []
    list << [ "Gene ID", genes.where(gene_id: @query.to_i) ] if @query.match?(/\A\d{1,18}\z/)
    list << [ "symbol", genes.where(symbol: spellings) ]
    list << [ "locus tag", genes.where(locus_tag: spellings) ]
    list << [ ->(synonyms) { "synonym #{Array(synonyms).find { |s| s.casecmp?(@query) } || @query}" },
              genes.where("gene_synonyms && ARRAY[?]::text[]", spellings) ]
    if upper.match?(REFSEQ)
      list << [ "transcript #{upper}", accession_scope(:transcript_accession, upper) ]
      list << [ "protein #{upper}", accession_scope(:protein_accession, upper) ]
      list << [ "isoform #{upper}", isoform_scope(upper) ]
    end
    if upper.match?(UNIPROT)
      list << [ "UniProt #{upper}", genes.where(uniprot_accession: upper.sub(/-\d+\z/, "")) ]
    end
    list
  end

  # NM_007294.4 exactly; NM_007294 as any version. The database collates as C,
  # so the LIKE prefix is an index range scan.
  def accession_scope(column, accession)
    return genes.where(column => accession) if accession.include?(".")

    genes.where("#{column} LIKE ?", "#{Gene.sanitize_sql_like(accession)}.%")
  end

  # Another isoform's transcript or protein: its row in `transcripts` names the
  # gene by NCBI GeneID and contig, the same pair the gene rows are keyed on.
  def isoform_scope(accession)
    transcripts = @genome.transcripts
    pattern = accession.include?(".") ? accession : "#{Gene.sanitize_sql_like(accession)}.%"
    operator = accession.include?(".") ? "=" : "LIKE"
    hits = transcripts
      .where("transcript_accession #{operator} :a OR protein_accession #{operator} :a", a: pattern)
      .where.not(ncbi_gene_id: nil)
      .limit(@limit)
      .pluck(:ncbi_gene_id, :chromosome_accession)
    return genes.none if hits.empty?

    conditions = hits.uniq.map do |gene_id, contig|
      Gene.sanitize_sql_array([ "(gene_id = ? AND chromosome_accession = ?)", gene_id.to_i, contig ])
    end
    genes.where(conditions.join(" OR "))
  end
end
