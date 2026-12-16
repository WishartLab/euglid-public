# Gene panels: the prioritization axis the manual workflow uses and the pipeline
# has never had.
#
# Every filter the cascade runs today is a property of the *variant* — how rare it
# is, how damaging it looks, how well it was called. A clinician's first question
# is different and comes first: is this variant in a gene that could plausibly
# cause *this* child's phenotype? Without that axis, a rare-disease trio surfaces
# thousands of rare damaging variants in genes with no relationship to the
# presentation, and the reviewer supplies the panel from memory.
#
# Membership is stored resolved rather than as a live query. A panel built from
# HPO terms on one day and re-run six months later would silently mean something
# different as the ontology and its gene annotations move, and a published run
# has to name exactly what it filtered on. `definition` records the recipe, the
# member rows record the answer, and rebuilding is explicit.
#
# gene_symbol is the join key because that is what the annotation payload carries
# (5,256,082 of 5,278,659 alleles on the reference trio, 99.6%). It is not a
# stable identifier -- symbols get renamed -- so members also keep ncbi_gene_id
# where the source supplied one, which is what a future symbol-drift repair would
# key on.
class CreateGenePanels < ActiveRecord::Migration[8.0]
  def change
    create_table :gene_panels do |t|
      t.string  :slug,        null: false
      t.string  :name,        null: false
      t.text    :description
      t.string  :source,      null: false, default: "manual"
      t.jsonb   :definition,  null: false, default: {}
      t.integer :gene_count,  null: false, default: 0
      t.datetime :built_at
      t.timestamps
      t.index :slug, unique: true
    end

    create_table :gene_panel_members do |t|
      t.references :gene_panel, null: false, foreign_key: true
      t.string :gene_symbol, null: false
      t.string :ncbi_gene_id
      # Why this gene is in the panel: which seed terms matched, and whether the
      # match was the term itself or a descendant of it. A reviewer asking "why is
      # this gene on my panel?" gets an answer without re-running the builder.
      t.jsonb :evidence, null: false, default: {}
      t.timestamps
      t.index %i[gene_panel_id gene_symbol], unique: true
      t.index :gene_symbol
    end
  end
end
