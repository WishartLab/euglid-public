require "open3"

module RegulatoryData
  # JASPAR CORE motifs (CC BY 4.0) for one genome's transcription factors,
  # with JASPAR's TF class and family, from the JASPAR SQLite release that
  # `regulatory:ingest_sources` downloads. The `sqlite3` command line tool
  # reads it (SQLITE3_PATH overrides the one on PATH); only the latest
  # version of each CORE matrix is used.
  #
  # A matrix belongs to a gene of this genome when one of its species is the
  # genome's (SourceCatalog taxids) and its UniProt accession or name matches
  # the gene ("species"). A gene no matrix of its own species reaches takes
  # matrices of the same JASPAR taxon group whose name is its symbol
  # ("taxon group"): rat and zebrafish from the vertebrate matrices, pea from
  # the plant ones. A dimer's matrix ("Ahr::Arnt") belongs to both genes.
  # Replaces the genome's motifs in one transaction.
  class MotifImporter
    TAX_GROUPS = { "human" => "vertebrates", "mouse" => "vertebrates", "rat" => "vertebrates",
                   "zebrafish" => "vertebrates", "fly" => "insects", "worm" => "nematodes",
                   "yeast" => "fungi", "pombe" => "fungi", "arabidopsis" => "plants", "pea" => "plants" }.freeze
    MATRICES = <<~SQL.squish.freeze
      SELECT m.ID, m.BASE_ID || '.' || m.VERSION, m.NAME,
        (SELECT group_concat(TAX_ID, ',') FROM MATRIX_SPECIES s WHERE s.ID = m.ID),
        (SELECT group_concat(ACC, ',') FROM MATRIX_PROTEIN p WHERE p.ID = m.ID),
        (SELECT group_concat(VAL, ' / ') FROM MATRIX_ANNOTATION a WHERE a.ID = m.ID AND a.TAG = 'class'),
        (SELECT group_concat(VAL, ' / ') FROM MATRIX_ANNOTATION a WHERE a.ID = m.ID AND a.TAG = 'family'),
        (SELECT VAL FROM MATRIX_ANNOTATION a WHERE a.ID = m.ID AND a.TAG = 'tax_group')
      FROM MATRIX m
      WHERE m.COLLECTION = 'CORE'
        AND m.VERSION = (SELECT max(VERSION) FROM MATRIX m2 WHERE m2.BASE_ID = m.BASE_ID AND m2.COLLECTION = 'CORE')
    SQL
    PFM = "SELECT ID, row, group_concat(val, ' ' ORDER BY col) FROM MATRIX_DATA GROUP BY ID, row".freeze

    Stats = Struct.new(:genes, :motifs, :by_species, :by_group, keyword_init: true)

    def initialize(genome:, sqlite_path:, sqlite3: ENV.fetch("SQLITE3_PATH", "sqlite3"))
      @genome = genome
      @sqlite_path = sqlite_path.to_s
      @sqlite3 = sqlite3
    end

    def run!
      raise ArgumentError, "JASPAR database not found: #{@sqlite_path}" unless File.file?(@sqlite_path)

      keys = SourceCatalog.keys_for_taxid(@genome.organism_id)
      taxids = keys.flat_map { |k| SourceCatalog.taxids_for_key(k) }.map(&:to_s)
      group = keys.filter_map { |k| TAX_GROUPS[k] }.first
      genes = gene_lookup
      matrices = load_matrices

      rows = {}
      matrices.each do |m|
        next unless (m[:taxa] & taxids).any?

        m[:names].each_with_index do |name, i|
          ncbi = genes[:uniprot][m[:accessions][i].to_s.downcase] || genes[:symbol][name.downcase]
          rows[[ ncbi, m[:id] ]] ||= row(ncbi, m, "species") if ncbi
        end
      end
      covered = rows.keys.map(&:first).to_set
      if group
        matrices.each do |m|
          next unless m[:group] == group && (m[:taxa] & taxids).empty?

          m[:names].each do |name|
            ncbi = genes[:symbol][name.downcase]
            rows[[ ncbi, m[:id] ]] ||= row(ncbi, m, "taxon group") if ncbi && !covered.include?(ncbi)
          end
        end
      end

      now = Time.current
      records = rows.values.map { |r| r.merge(genome_id: @genome.id, created_at: now, updated_at: now) }
      RegulatoryMotif.transaction do
        RegulatoryMotif.where(genome_id: @genome.id).delete_all
        records.each_slice(2_000) { |slice| RegulatoryMotif.insert_all(slice) }
      end
      Stats.new(genes: records.map { |r| r[:ncbi_gene_id] }.uniq.size, motifs: records.size,
                by_species: records.count { |r| r[:matched_by] == "species" },
                by_group: records.count { |r| r[:matched_by] == "taxon group" })
    end

    private

    def row(ncbi, matrix, matched_by)
      { ncbi_gene_id: ncbi, matrix_id: matrix[:id], name: matrix[:name], tf_class: matrix[:tf_class],
        tf_family: matrix[:tf_family], matrix_taxon_ids: matrix[:taxa].map(&:to_i), matched_by: matched_by,
        pfm: matrix[:pfm] }
    end

    # Unique symbol and UniProt accession => NCBI Gene ID; a symbol several
    # genes share is left out rather than guessed.
    def gene_lookup
      rows = @genome.genes.where.not(gene_id: nil).pluck(:gene_id, :symbol, :uniprot_accession)
      unique = lambda do |column|
        rows.group_by { |r| r[column].to_s.downcase }.each_with_object({}) do |(key, matches), index|
          ids = matches.map(&:first).uniq
          index[key] = ids.first if key.present? && ids.one?
        end
      end
      { symbol: unique.call(1), uniprot: unique.call(2) }
    end

    def load_matrices
      pfms = Hash.new { |h, k| h[k] = {} }
      query(PFM).each { |id, base, values| pfms[id][base] = values.split.map(&:to_f) }
      query(MATRICES).map do |id, matrix_id, name, taxa, accessions, tf_class, tf_family, group|
        { id: matrix_id, name: name, names: name.split("::"), taxa: taxa.to_s.split(","),
          accessions: accessions.to_s.split(","), tf_class: tf_class.presence, tf_family: tf_family.presence,
          group: group, pfm: pfms[id] }
      end
    end

    def query(sql)
      out, err, status = Open3.capture3(@sqlite3, "-separator", "\t", @sqlite_path, sql)
      raise "sqlite3 failed on #{@sqlite_path}: #{err.strip}" unless status.success?

      out.each_line.map { |line| line.chomp.split("\t", -1) }
    end
  end
end
