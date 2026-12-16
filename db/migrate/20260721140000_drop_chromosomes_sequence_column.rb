# Drops chromosomes.sequence — the ~266 GB (compressed) of nucleotide sequence
# that has been moved to on-disk reference FASTAs.
#
# THIS IS THE DESTRUCTIVE, FINAL STEP. Run it only after:
#   1. `rake reference_fasta:export` has exported every genome, and
#   2. `rake reference_fasta:verify` reports zero problems, and
#   3. the repointed Api::VariantsController#sequence reader is deployed.
#
# It is guarded: `up` refuses to drop the column unless every genome that still
# has stored sequence also has a reference FASTA present on disk. If the guard
# trips, the migration raises and the column is left intact — a blocked deploy is
# the correct outcome, far better than deleting sequence that isn't safely on
# disk yet. Set ALLOW_UNVERIFIED_DROP=1 only if you have deliberately decided to
# override the guard.
#
# Reclaiming disk: DROP COLUMN is a fast metadata operation; the underlying TOAST
# storage is freed by a later VACUUM. To return the space to the OS promptly,
# run `VACUUM FULL chromosomes;` (takes an exclusive lock and needs temporary
# space) or, online, `pg_repack -t chromosomes`.
#
# Irreversible: `down` cannot resurrect the sequence. Re-import from the FASTA
# files (rake reference_fasta:* wrote them) or restore from a backup.
class DropChromosomesSequenceColumn < ActiveRecord::Migration[8.0]
  def up
    unless column_exists?(:chromosomes, :sequence)
      say "chromosomes.sequence already removed — nothing to do"
      return
    end

    guard_all_sequence_is_on_disk! unless ENV["ALLOW_UNVERIFIED_DROP"] == "1"

    remove_column :chromosomes, :sequence
    say "Dropped chromosomes.sequence. Run `VACUUM FULL chromosomes;` (or pg_repack) to reclaim disk."
  end

  def down
    raise ActiveRecord::IrreversibleMigration,
      "chromosomes.sequence cannot be restored by rollback. Re-import from the " \
      "per-genome reference FASTAs (data/genomes/**/<accession>.fna.gz) or restore from backup."
  end

  private

  # Refuse unless every genome that still carries stored sequence has a reference
  # FASTA on disk. Uses a single SQL probe rather than loading any sequence.
  def guard_all_sequence_is_on_disk!
    genome_ids_with_sequence = select_values(<<~SQL).map(&:to_i)
      SELECT DISTINCT genome_id
      FROM chromosomes
      WHERE sequence IS NOT NULL AND octet_length(sequence) > 0 AND genome_id IS NOT NULL
    SQL

    return if genome_ids_with_sequence.empty?

    unverified = []
    Genome.where(id: genome_ids_with_sequence).find_each do |g|
      path = g.reference_fasta_path
      unverified << g.accession_number if path.blank? || !File.exist?(path.to_s)
    end

    # Orphan sequence rows (no genome_id) can't be checked against a genome FASTA.
    orphan_count = select_value(<<~SQL).to_i
      SELECT count(*) FROM chromosomes
      WHERE sequence IS NOT NULL AND octet_length(sequence) > 0 AND genome_id IS NULL
    SQL

    return if unverified.empty? && orphan_count.zero?

    msg = +"Refusing to drop chromosomes.sequence — sequence is not fully on disk yet.\n"
    if unverified.any?
      msg << "  #{unverified.size} genome(s) have stored sequence but no reference FASTA, e.g.: "
      msg << unverified.first(10).join(", ")
      msg << "\n  Run `rake reference_fasta:export` (then `:verify`) first.\n"
    end
    if orphan_count.positive?
      msg << "  #{orphan_count} chromosome row(s) have sequence but no genome_id and can't be verified.\n"
    end
    msg << "  Override with ALLOW_UNVERIFIED_DROP=1 only if this is intentional."
    raise msg
  end
end
