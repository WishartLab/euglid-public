# The map and the `genes` table were built from NCBI's *product* report, which
# only answers for a locus that has a RefSeq product. Measured on production
# 2026-09-18: yeast held 6,157 of its 6,477 annotated loci (every one of its
# 299 tRNAs and all 18 pseudogenes missing); human held 1,204 of 17,070
# pseudogenes. The GFF3 gene/pseudogene rows are the authority, so gene rows
# are now loaded from them (docs/GENOME_BROWSER_TRACKER.md D1, D5).
#
#   * `biotype` is NCBI's `gene_biotype` verbatim (protein_coding, lncRNA,
#     tRNA, transcribed_pseudogene, V_segment, ...). `gene_type` is left alone:
#     it holds the older product-report vocabulary and the gene-count buckets
#     still read it.
#   * `biotype_family` is the drawing/filtering family the map groups by, one
#     of PROTEIN_CODING / LNCRNA / SMALL_RNA / PSEUDOGENE / IG_TCR / OTHER_RNA.
#   * `xrefs` is the gene row's full `Dbxref` map — GeneID plus HGNC, MIM,
#     Ensembl, and the model-organism databases. Nothing but GeneID survived
#     before, so the card could link no organism database at all.
#   * `gene_gff_id` identifies the locus within one annotation release, for
#     reconciling a re-run against rows whose GeneID is absent.
#
# All nullable: a row the gene-locus pass has not reached keeps its old shape.
class AddBiotypeAndXrefsToGenes < ActiveRecord::Migration[8.0]
  def change
    change_table :genes, bulk: true do |t|
      t.string :biotype, comment: "NCBI gene_biotype from the GFF3 gene row (protein_coding, lncRNA, tRNA, pseudogene, V_segment, ...)."
      t.string :biotype_family, comment: "Drawing/filtering family: PROTEIN_CODING, LNCRNA, SMALL_RNA, PSEUDOGENE, IG_TCR, OTHER_RNA."
      t.jsonb :xrefs, comment: "Full Dbxref map from the GFF3 gene row: {GeneID, HGNC, MIM, Ensembl, SGD, FLYBASE, ...}. nil = not parsed yet."
      t.string :gene_gff_id, comment: "The GFF3 ID of the gene row (gene-YAL068C); unique within one annotation release, not across them."
    end

    add_index :genes, [ :genome_id, :biotype_family ]
    # The gene-locus pass reconciles on (genome_id, gene_id); 155 duplicate
    # pairs exist from earlier concurrent builds, so this cannot be unique yet.
    add_index :genes, [ :genome_id, :gene_id ]
  end
end
