# Adds the `annotated_table` value to the job_type enum for external annotated-table
# submissions (TCAG TSV etc.). `ALTER TYPE ... ADD VALUE` cannot run inside a
# transaction, hence disable_ddl_transaction!. Removing an enum value is not
# supported by Postgres without recreating the type, so `down` is a no-op.
class AddAnnotatedTableJobType < ActiveRecord::Migration[8.0]
  disable_ddl_transaction!

  def up
    execute "ALTER TYPE job_type ADD VALUE IF NOT EXISTS 'annotated_table'"
  end

  def down
    # Postgres cannot drop an enum value; leaving it in place is harmless.
  end
end
