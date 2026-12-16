# What the two structure cards share: the variant evidence panel's
# (VariantStructure, one residue) and the genome viewer's gene card
# (GeneProteinStructure, the whole protein). Both ask the bioservice's
# /structures/resolve and hand the browser its answer with same-origin URLs.
module ProteinStructures
  module_function

  # Where the bioservice caches structures; the same rule it applies
  # (STRUCTURE_CACHE_DIR, else DATA_DIR/structures).
  def cache_root
    ENV["STRUCTURE_CACHE_DIR"].presence ||
      File.join(ENV["DATA_DIR"].presence || Rails.root.join("data").to_s, "structures")
  end

  def gene_json(gene)
    {
      symbol: gene.symbol, gene_id: gene.gene_id,
      uniprot_accession: gene.uniprot_accession, uniprot_isoform: gene.uniprot_isoform,
      uniprot_reviewed: gene.uniprot_reviewed,
      transcript_accession: gene.transcript_accession, protein_accession: gene.protein_accession,
      protein_length: gene.protein_sequence.to_s.delete_suffix("*").length
    }
  end

  # The bioservice names files relative to the cache root; the browser reads
  # them from this origin (Api::StructuresController), never from PDBe or EBI.
  def with_urls(answer)
    structures = Array(answer["structures"]).map do |structure|
      structure.merge(
        "url" => "/api/structures/#{structure['file']}",
        "pae_url" => structure["pae_file"].presence && "/api/structures/#{structure['pae_file']}"
      )
    end
    answer.except("uniprot_accession", "uniprot_isoform", "sequence_md5").merge("structures" => structures)
  end
end
