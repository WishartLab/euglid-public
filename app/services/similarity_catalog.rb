# Export assembly-local coordinates for an offline index rebuild. No sequences
# cross HTTP and the bioservice never queries PostgreSQL.
class SimilarityCatalog
  def self.build!(genome)
    require "tempfile"
    Tempfile.create([ ".similarity-catalog-", ".json" ], File.dirname(genome.similarity_tsv_path)) do |file|
      export(genome, file.path)
      BioServiceClient.build_similarity(genome, file.path)
    end
  end

  def self.export(genome, path)
    contigs = genome.chromosomes.order(:id).map do |c|
      { id: c.chr_accession, label: c.name.presence || c.chr_accession, length: c.sequence_length }
    end
    lengths = contigs.to_h { |c| [ c[:id], c[:length] ] }
    proteins = {}
    sequence_lengths = genome.genes.where.not(protein_accession: [ nil, "" ])
      .pluck(:protein_accession, Arel.sql("LENGTH(protein_sequence)")).to_h
    genome.transcripts.where.not(protein_accession: [ nil, "" ]).find_each do |tx|
      next if tx.pseudo || tx.cds.blank?
      next unless valid_locus?(tx.chromosome_accession, tx.start, tx.stop, lengths)
      record = {
        accession: tx.protein_accession, gene_id: (tx.ncbi_gene_id || tx.gene_gff_id).to_s,
        symbol: tx.gene_symbol.presence || tx.locus_tag.presence || tx.protein_accession,
        product: tx.product, contig: tx.chromosome_accession, start: tx.start, stop: tx.stop,
        strand: tx.strand, length: sequence_lengths[tx.protein_accession], representative: tx.is_representative
      }
      previous = proteins[tx.protein_accession]
      if previous && [ previous[:gene_id], previous[:contig] ] != [ record[:gene_id], record[:contig] ]
        previous[:ambiguous] = true
        next
      end
      proteins[tx.protein_accession] = record if previous.nil? || (tx.is_representative && !previous[:ambiguous])
    end
    # Older references may not have transcript enrichment yet. Retain their
    # exact protein accession mappings, reporting all other TSV rows unmapped.
    transcript_accessions = proteins.keys.to_set
    genome.genes.where.not(protein_accession: [ nil, "" ])
      .select(*SubmissionReference::GENE_COLUMNS).find_each do |gene|
      next if transcript_accessions.include?(gene.protein_accession)
      next unless valid_locus?(gene.chromosome_accession, gene.start, gene.stop, lengths)
      record = {
        accession: gene.protein_accession, gene_id: (gene.gene_id || gene.locus_tag || "row:#{gene.id}").to_s,
        symbol: gene.symbol.presence || gene.name.presence || gene.protein_accession,
        product: SubmissionReference.product_for(gene), contig: gene.chromosome_accession,
        start: gene.start, stop: gene.stop, strand: gene.orientation == "minus" ? -1 : 1,
        length: sequence_lengths[gene.protein_accession], representative: nil
      }
      previous = proteins[gene.protein_accession]
      if previous && [ previous[:gene_id], previous[:contig] ] != [ record[:gene_id], record[:contig] ]
        previous[:ambiguous] = true
      else
        proteins[gene.protein_accession] ||= record
      end
    end
    raise "No mapped proteins for #{genome.accession_number}" if proteins.empty?
    File.write(path, { proteins: proteins, contigs: contigs }.to_json)
    path
  end

  def self.valid_locus?(contig, start, stop, lengths)
    start && stop && lengths[contig] && start >= 1 && stop >= start && stop <= lengths[contig]
  end
  private_class_method :valid_locus?
end
