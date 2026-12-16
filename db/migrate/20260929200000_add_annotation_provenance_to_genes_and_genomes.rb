# Where a gene row's UniProt function came from, and when a genome's gene rows
# were last rebuilt from its own annotation (rake genomes:refresh_annotation).
#
# `uniprot_match` names the join step that found the entry: `refseq` (the
# representative protein is a RefSeq cross-reference), `sequence` (the same
# sequence), `gene_protein` (another protein of the gene), `ncbi_link` (NCBI's
# GeneID -> Swiss-Prot link) or `gene_id`. `uniprot_isoform` is the UniProt
# isoform the displayed protein is; UniProt's feature positions apply to it only
# when it is the entry's canonical isoform.
class AddAnnotationProvenanceToGenesAndGenomes < ActiveRecord::Migration[8.0]
  def change
    add_column :genes, :uniprot_reviewed, :boolean,
               comment: "Swiss-Prot (true) or TrEMBL (false) entry behind uniprot_accession; nil when none joined."
    add_column :genes, :uniprot_match, :string,
               comment: "Join step that found the UniProt entry: refseq, sequence, gene_protein, ncbi_link, gene_id."
    add_column :genes, :uniprot_isoform, :string,
               comment: "UniProt isoform the stored protein is (P38398-1); nil when unknown."

    add_column :genomes, :annotation_refreshed_at, :datetime,
               comment: "When genes were last rebuilt from this assembly's own annotation (genomes:refresh_annotation)."
    add_column :genomes, :annotation_sources, :jsonb,
               comment: "Counts and source versions from that rebuild: UniProt release and matches, InterPro coverage, GO by source."
  end
end
