class ConvertUuidPksToBigint < ActiveRecord::Migration[8.0]
  disable_ddl_transaction!

  TABLES_WITH_UUID_PK = %w[
    genomes
    chromosomes
    genes
    metabolites
    metabolomes
    gene_metabolites
    clin_var_variants
  ].freeze

  CHILD_FKS = [
    { child: :chromosomes,      column: :genome_id,     parent: :genomes,     null: true,  on_delete: :nullify  },
    { child: :genes,            column: :genome_id,     parent: :genomes,     null: false, on_delete: :cascade  },
    { child: :genes,            column: :chromosome_id, parent: :chromosomes, null: true,  on_delete: :nullify  },
    { child: :metabolomes,      column: :genome_id,     parent: :genomes,     null: false, on_delete: :cascade  },
    { child: :metabolomes,      column: :metabolite_id, parent: :metabolites, null: false, on_delete: :cascade  },
    { child: :gene_metabolites, column: :gene_id,       parent: :genes,       null: false, on_delete: :cascade  },
    { child: :gene_metabolites, column: :metabolite_id, parent: :metabolites, null: false, on_delete: :cascade  }
  ].freeze

  def up
    say_with_time "Pass 1: add bigserial id_bigint on every table with a UUID PK" do
      TABLES_WITH_UUID_PK.each do |table|
        execute "ALTER TABLE #{table} ADD COLUMN id_bigint BIGSERIAL"
      end
      # jobs: PK is currently job_id (uuid), not id. Add a fresh bigint id.
      execute "ALTER TABLE jobs ADD COLUMN id BIGSERIAL"
    end

    say_with_time "Pass 2: add bigint FK shadow columns on children" do
      CHILD_FKS.each do |fk|
        execute "ALTER TABLE #{fk[:child]} ADD COLUMN #{fk[:column]}_bigint BIGINT"
      end
    end

    say_with_time "Pass 3: populate child FK shadows from parent.id_bigint" do
      CHILD_FKS.each do |fk|
        execute <<~SQL
          UPDATE #{fk[:child]} c
             SET #{fk[:column]}_bigint = p.id_bigint
            FROM #{fk[:parent]} p
           WHERE c.#{fk[:column]} = p.id
        SQL
      end
    end

    say_with_time "Pass 4: drop FK constraints, drop UUID FK columns, rename bigint shadows in" do
      CHILD_FKS.each do |fk|
        remove_foreign_key fk[:child], fk[:parent], column: fk[:column] if foreign_key_exists?(fk[:child], fk[:parent], column: fk[:column])
        execute "ALTER TABLE #{fk[:child]} DROP COLUMN #{fk[:column]}"
        execute "ALTER TABLE #{fk[:child]} RENAME COLUMN #{fk[:column]}_bigint TO #{fk[:column]}"
        execute "ALTER TABLE #{fk[:child]} ALTER COLUMN #{fk[:column]} SET NOT NULL" unless fk[:null]
      end
    end

    say_with_time "Pass 5: swap parent PKs (drop UUID id, rename id_bigint to id, set PK + index)" do
      TABLES_WITH_UUID_PK.each do |table|
        execute "ALTER TABLE #{table} DROP CONSTRAINT #{table}_pkey"
        execute "ALTER TABLE #{table} DROP COLUMN id"
        execute "ALTER TABLE #{table} RENAME COLUMN id_bigint TO id"
        execute "ALTER TABLE #{table} ADD PRIMARY KEY (id)"
      end

      # jobs: drop PK on job_id (uuid), convert job_id to varchar, make id the new PK
      execute "ALTER TABLE jobs DROP CONSTRAINT jobs_pkey"
      execute "ALTER TABLE jobs ALTER COLUMN job_id TYPE varchar(255) USING job_id::text"
      execute "ALTER TABLE jobs ALTER COLUMN job_id SET NOT NULL"
      execute "ALTER TABLE jobs ADD PRIMARY KEY (id)"
      execute "CREATE UNIQUE INDEX index_jobs_on_job_id ON jobs (job_id)"
    end

    say_with_time "Pass 6: rebuild FK constraints on bigint columns" do
      CHILD_FKS.each do |fk|
        add_foreign_key fk[:child], fk[:parent], column: fk[:column], on_delete: fk[:on_delete]
      end
    end

    say_with_time "Pass 7: rename clin_var_variants → clinvar_variants and its default-named indexes" do
      execute "ALTER TABLE clin_var_variants RENAME TO clinvar_variants"
      execute "ALTER INDEX index_clin_var_variants_on_clinical_significance RENAME TO index_clinvar_variants_on_clinical_significance"
      execute "ALTER INDEX index_clin_var_variants_on_rs_id                 RENAME TO index_clinvar_variants_on_rs_id"
      execute "ALTER INDEX index_clin_var_variants_on_variation_id          RENAME TO index_clinvar_variants_on_variation_id"
      execute "ALTER INDEX clin_var_variants_pkey                           RENAME TO clinvar_variants_pkey"
      # idx_clinvar_chrom_pos and idx_clinvar_chrom_pos_ref_alt already use the short name — leave alone.
    end

    say_with_time "Pass 8: rename `_id_bigint_seq` sequences to canonical `_id_seq`" do
      # Pass 1 created BIGSERIAL on a column called id_bigint, which named the
      # sequence <table>_id_bigint_seq. Rename to the canonical Rails form.
      (TABLES_WITH_UUID_PK - %w[clin_var_variants]).each do |table|
        execute "ALTER SEQUENCE #{table}_id_bigint_seq RENAME TO #{table}_id_seq"
      end
      execute "ALTER SEQUENCE clin_var_variants_id_bigint_seq RENAME TO clinvar_variants_id_seq"
    end

    say_with_time "Pass 9: drop stale uuid default on jobs.job_id" do
      # The original column was uuid DEFAULT gen_random_uuid(). The cast to
      # varchar preserved the default expression; remove it so app-level
      # inserts rely on the model's assign_job_id callback.
      execute "ALTER TABLE jobs ALTER COLUMN job_id DROP DEFAULT"
    end
  end

  def down
    raise ActiveRecord::IrreversibleMigration,
          "UUID → bigint conversion is one-way. Restore from the pg_dump snapshot at " \
          ".db-backups/euglid_development_pre_bigint_*.sql.gz instead."
  end
end
