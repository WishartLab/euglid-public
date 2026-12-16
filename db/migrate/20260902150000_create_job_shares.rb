# Revocable, expiring capability links for completed submission results.
#
# The browser receives the random token exactly once. PostgreSQL keeps only its
# SHA-256 digest, so a database read cannot be turned into working share links.
class CreateJobShares < ActiveRecord::Migration[8.0]
  def change
    create_table :job_shares do |t|
      t.references :job, null: false, foreign_key: { on_delete: :cascade }
      t.string :token_digest, null: false
      t.datetime :expires_at, null: false
      t.datetime :revoked_at

      t.timestamps
    end

    add_index :job_shares, :token_digest, unique: true
    add_index :job_shares, [ :job_id, :revoked_at ]
  end
end
