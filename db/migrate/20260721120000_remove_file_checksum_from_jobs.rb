# Drops `jobs.file_checksum`, which no code has ever read or written.
#
# The column arrived from migration 20260713170000, which was run against a
# developer database but never committed to any branch — so it existed in
# `schema.rb` (and therefore in every database built by `db:schema:load`) with
# nothing to explain it, and not at all in databases built by `db:migrate`.
#
# `if_exists` / `if_not_exists` are what make that split safe: this migration
# has to be a no-op wherever the column was never created, rather than failing
# the whole migration run.
class RemoveFileChecksumFromJobs < ActiveRecord::Migration[8.0]
  def up
    remove_column :jobs, :file_checksum, if_exists: true
  end

  def down
    add_column :jobs, :file_checksum, :string, if_not_exists: true
  end
end
