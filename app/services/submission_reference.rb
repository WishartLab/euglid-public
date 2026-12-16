# Rails exports only what the bioservice needs to transfer annotation from the
# selected reference onto an upload; the bioservice never reads SQL.
#
# Two temporary artifacts are written beside the upload:
#
# * `reference_genes.jsonl` — one line per reference locus: coordinates, strand,
#   the representative transcript's CDS segments and genetic code (so the
#   projected copy can be checked for an intact reading frame), and the
#   annotation fields the results page shows as transferred from the reference.
# * `reference_proteins.faa` — the stored protein sequence of every coding
#   locus, named by gene row id, for the protein-level (miniprot) evidence
#   track. Nil when the reference has no protein sequences at all.
#
# Nucleotide sequences are never exported; the bioservice reads the bgzip'd
# reference FASTA already on disk and its `.fai` index.
class SubmissionReference
  GENE_COLUMNS = %i[
    id gene_id locus_tag symbol name gene_type chromosome_accession start stop orientation
    protein_accession uniprot_accession protein_name_full gene_function
  ].freeze

  # Placeholder written by the NCBI ingest when no description exists.
  NO_DESCRIPTION = "No description available"

  # Returns the artifact paths the bioservice request needs plus a `:stats`
  # entry the worker logs (`loci`, `duplicate_rows`, `rows_without_coordinates`).
  def self.prepare!(accession, directory)
    genome = Genome.find_by!(accession_number: accession, status: "complete")
    fasta = Rails.root.join(genome.reference_fasta_path.to_s)
    unless genome.reference_fasta_path.present? && File.file?(fasta) && File.size?(fasta)
      raise "Selected reference has no readable local FASTA; rebuild its reference data"
    end
    fai = genome.reference_fai_path.present? ? Rails.root.join(genome.reference_fai_path) : nil
    fai = nil unless fai && File.file?(fai) && File.size?(fai)
    # The contamination screen sets the reference's own k-mers aside.
    signature = genome.sourmash_signature_path.present? ? Rails.root.join(genome.sourmash_signature_path) : nil
    signature = nil unless signature && File.file?(signature) && File.size?(signature)

    genes_path = File.join(directory, "reference_genes.jsonl")
    proteins_path = File.join(directory, "reference_proteins.faa")
    cds_by_gene = representative_cds(genome)
    loci, duplicates, without_coordinates = representative_rows(genome)

    File.open("#{genes_path}.tmp", "w") do |file|
      loci.each { |gene| file.puts(gene_record(gene, cds_by_gene[cds_key(gene)]).to_json) }
    end
    raise "Selected reference has no gene annotations" if loci.empty?

    protein_count = write_proteins("#{proteins_path}.tmp", genome, loci.map(&:id))

    File.rename("#{genes_path}.tmp", genes_path)
    if protein_count.zero?
      File.delete("#{proteins_path}.tmp")
      proteins_path = nil
    else
      File.rename("#{proteins_path}.tmp", proteins_path)
    end

    {
      reference_fasta_path: fasta.to_s, reference_fai_path: fai&.to_s,
      reference_genes_path: genes_path, reference_proteins_path: proteins_path,
      reference_signature_path: signature&.to_s,
      provenance: { assembly_accession: genome.accession_number, assembly_info: genome.assembly_info,
                    annotation_release: genome.annotation_release, annotation_info: genome.annotation_info,
                    annotation_refreshed_at: genome.annotation_refreshed_at,
                    annotation_sources: genome.annotation_sources, export_format: "reference-loci-v1",
                    export_statistics: { loci: loci.size, duplicate_rows: duplicates, rows_without_coordinates: without_coordinates },
                    # The kingdom picks the completeness marker set (animals, land
                    # plants, fungi); phylum and class tell land plants from algae.
                    taxonomy: { kingdom: genome.kingdom, phylum: genome.phylum, class_name: genome.class_name },
                    # Names ("VII", "MT") and molecule types, so the report can name
                    # chromosomes and flag upload sequence that is organellar.
                    reference_contigs: genome.chromosomes.where.not(chr_accession: nil).map do |contig|
                      { accession: contig.chr_accession, name: contig.display_name, molecule_type: contig.molecule_type }
                    end },
      stats: { loci: loci.size, duplicate_rows: duplicates, rows_without_coordinates: without_coordinates }
    }
  ensure
    [ genes_path, proteins_path ].compact.each do |path|
      File.delete("#{path}.tmp") if File.exist?("#{path}.tmp")
    end
  end

  # One gene row per locus. Repeated NCBI ingestion has left exact duplicate
  # rows for some references (yeast 4x, human 2x) and placeholder rows with no
  # coordinates; counting each row as a gene would overstate every number on
  # the results page and make copies of one gene compete as ambiguous
  # placements. The locus is the NCBI GeneID, then the locus tag, then the row
  # itself. The row with the longest protein wins, then the lowest id.
  #
  # Only lightweight columns are held for the whole table; protein sequences
  # are fetched afterwards for the winning rows alone.
  def self.representative_rows(genome)
    best = {}
    duplicates = without_coordinates = 0
    genome.genes
          .select(*GENE_COLUMNS, "LENGTH(protein_sequence) AS protein_length")
          .find_each do |gene|
      if gene.start.nil? || gene.stop.nil? || gene.chromosome_accession.blank?
        without_coordinates += 1
        next
      end
      key = gene.gene_id || gene.locus_tag.presence || "row:#{gene.id}"
      current = best[key]
      if current.nil?
        best[key] = gene
      else
        duplicates += 1
        best[key] = gene if better_row?(gene, current)
      end
    end
    [ best.values.sort_by(&:id), duplicates, without_coordinates ]
  end

  def self.better_row?(gene, current)
    ([ gene.protein_length.to_i, -gene.id ] <=> [ current.protein_length.to_i, -current.id ]).positive?
  end
  private_class_method :better_row?

  # The representative isoform's locus, CDS segments, and genetic code, keyed
  # by NCBI GeneID and by gene row id. Transcripts are linked to whichever
  # duplicate row the ingester matched first, so the GeneID key is what
  # survives dedup.
  #
  # The transcript's coordinates define the locus when one exists. They come
  # from the assembly's own GFF3, whereas a gene row is one transcript's span
  # from a separate ingest: for human, 6% of coding rows are shorter than the
  # representative isoform and 8% of rows sit on another assembly's contigs.
  #
  # Non-coding and pseudogene transcripts still define the locus but carry no
  # CDS model. `partial` transcripts keep theirs: NCBI flags a UTR-less mRNA as
  # a partial *transcript* (every yeast mRNA is), which says nothing about the
  # CDS; the bioservice checks the reference CDS itself before judging a
  # projected copy.
  def self.representative_cds(genome)
    map = {}
    genome.transcripts
          .where(is_representative: true)
          .pluck(:gene_id, :ncbi_gene_id, :chromosome_accession, :start, :stop, :orientation,
                 :cds, :transl_table, :pseudo)
          .each do |gene_row_id, ncbi_gene_id, contig, start, stop, orientation, cds, transl_table, pseudo|
      model = { contig: contig, start: start, stop: stop, orientation: orientation,
                cds: pseudo ? nil : cds.presence, transl_table: transl_table }
      map["ncbi:#{ncbi_gene_id}"] ||= model if ncbi_gene_id.present?
      map["row:#{gene_row_id}"] ||= model if gene_row_id
    end
    map
  end

  def self.cds_key(gene)
    gene.gene_id ? "ncbi:#{gene.gene_id}" : "row:#{gene.id}"
  end

  def self.gene_record(gene, model)
    locus = model || { contig: gene.chromosome_accession, start: gene.start, stop: gene.stop,
                       orientation: gene.orientation }
    record = {
      id: gene.id, gene_id: gene.gene_id,
      name: gene.symbol.presence || gene.name.presence || gene.locus_tag.presence || gene.id.to_s,
      type: gene.gene_type, contig: locus[:contig],
      start: locus[:start], stop: locus[:stop], strand: locus[:orientation] == "minus" ? -1 : 1,
      product: product_for(gene),
      protein_accession: gene.protein_accession.presence,
      uniprot_accession: gene.uniprot_accession.presence
    }
    if model && model[:cds]
      record[:cds] = model[:cds]
      record[:transl_table] = model[:transl_table] if model[:transl_table]
    end
    record
  end

  def self.product_for(gene)
    product = gene.protein_name_full.presence || gene.gene_function.presence
    product unless product == NO_DESCRIPTION
  end

  def self.write_proteins(path, genome, gene_ids)
    count = 0
    File.open(path, "w") do |file|
      gene_ids.each_slice(2_000) do |ids|
        genome.genes.where(id: ids).where.not(protein_sequence: [ nil, "" ])
              .select(:id, :protein_sequence).order(:id).each do |gene|
          sequence = gene.protein_sequence.to_s.gsub(/[^A-Za-z]/, "")
          next if sequence.empty?

          file.puts(">#{gene.id}")
          file.puts(sequence)
          count += 1
        end
      end
    end
    count
  end
  private_class_method :write_proteins
end
