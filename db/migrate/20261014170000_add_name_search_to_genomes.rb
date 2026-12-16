# Genome search matches any part of any name a genome goes by, and NCBI's
# taxonomy keeps more of those than the genome row does: garden pea is
# Lathyrus oleraceus at NCBI, but people still look for Pisum sativum, or "pea".
#
# other_names holds NCBI's synonyms and other common names, one per line
# (genomes:refresh_other_names). search_text is every searchable name in lower
# case, one per line, computed by PostgreSQL so it can never go stale, with a
# trigram index so a substring search reads the index rather than the table.
class AddNameSearchToGenomes < ActiveRecord::Migration[8.0]
  def change
    enable_extension "pg_trgm"

    add_column :genomes, :other_names, :text,
               comment: "NCBI taxonomy synonyms and other common names, one per line (genomes:refresh_other_names)."
    add_column :genomes, :search_text, :virtual, type: :text, stored: true, as: <<~SQL.squish
      lower(
        coalesce(common_name, '') || E'\\n' || coalesce(species, '') || E'\\n' ||
        coalesce(genome_name, '') || E'\\n' || coalesce(other_names, '') || E'\\n' ||
        coalesce(genus, '') || E'\\n' || coalesce(family, '') || E'\\n' ||
        coalesce(accession_number, '') || E'\\n' || coalesce(paired_accession, '')
      )
    SQL
    add_index :genomes, :search_text, using: :gin, opclass: :gin_trgm_ops
  end
end
