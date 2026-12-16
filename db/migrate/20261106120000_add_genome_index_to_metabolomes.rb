class AddGenomeIndexToMetabolomes < ActiveRecord::Migration[8.0]
  # The genome page lists a species' metabolites a page at a time, joining
  # metabolomes on genome_id, which had no index: every page and every download
  # seq-scanned the whole table. Not unique, although Metabolome validates the
  # pair, because the legacy imports wrote rows outside that validation.
  disable_ddl_transaction!

  def change
    add_index :metabolomes, [ :genome_id, :metabolite_id ],
              algorithm: :concurrently,
              if_not_exists: true,
              name: "index_metabolomes_on_genome_id_and_metabolite_id"
  end
end
