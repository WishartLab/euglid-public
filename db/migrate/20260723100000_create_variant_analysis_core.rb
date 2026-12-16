# Canonical annotated-variant schema (Stage A of the variant-pipeline refactor).
#
# Three facts about every variant, split by what changes and what doesn't:
#   alleles        the variant itself (chr/pos/ref/alt) — global, deduplicated
#   variant_calls  the genotype — one row per sample per allele
#   run_variants   site QC + derived state (inheritance, pass) — one per (run, allele)
# plus analysis_runs (one per submission — the reproducibility receipt) and
# samples (the 1..N people; pedigree optional).
#
# Assembly identity is carried as accession STRINGS, not integer FKs to genomes/
# chromosomes: the assembly registry (prior design Phase 0) does not exist yet, the
# existing gene track already joins on accession strings, and allele_hash is built
# from accessions regardless. Nullable genome/chromosome references are included so
# the registry can backfill them later without a migration.
class CreateVariantAnalysisCore < ActiveRecord::Migration[8.0]
  def change
    create_table :analysis_runs do |t|
      t.references :job, null: false, foreign_key: { on_delete: :cascade }

      t.string  :assembly_accession,  null: false            # GCF_000001405.40
      t.string  :annotation_provider, null: false            # euglid_native | external_table
      t.string  :study_design,        null: false            # singleton|duo|trio|quad|extended_family|cohort|sites_only
      t.boolean :joint_called                                # false => merged per-sample; de novo is low-confidence
      t.string  :variant_caller                              # from ##source
      t.string  :available_fields, array: true, default: [], null: false  # INFO/FORMAT/columns actually present
      t.references :annotation_profile, foreign_key: true    # null for native runs

      # Provenance / reproducibility
      t.string  :pipeline_version
      t.string  :reference_fasta_md5
      t.jsonb   :tool_versions,       default: {}, null: false
      t.string  :normalization_status                        # strict | degraded | failed | n/a
      t.integer :records_in
      t.integer :records_loaded
      t.integer :records_rejected
      t.jsonb   :stage_timings,       default: {}, null: false

      t.timestamps
    end
    add_index :analysis_runs, :study_design

    # Global, deduplicated by allele_hash. Enables annotation caching and internal
    # allele frequency across runs. Long indels exceed btree's row-size limit, so
    # uniqueness is enforced on the fixed-width hash, never on (ref, alt) directly.
    create_table :alleles do |t|
      t.string  :assembly_accession,   null: false           # GCF_000001405.40
      t.string  :chromosome_accession, null: false           # NC_000001.11
      t.string  :chrom_label                                 # chr1 / 1 — as submitted, for display
      t.bigint  :pos,     null: false                        # normalized, 1-based
      t.bigint  :end_pos, null: false                        # = pos for SNVs; span otherwise
      t.text    :ref, null: false
      t.text    :alt, null: false
      t.string  :allele_hash,   null: false                  # sha256(assembly:contig:pos:ref:alt)
      t.string  :variant_class, null: false                  # SNV|MNV|INS|DEL|INDEL|DUP|INV|BND|CNV

      # Forward-compat for the assembly registry — backfilled later, no FK churn.
      t.references :genome,     foreign_key: true
      t.references :chromosome, foreign_key: true

      t.datetime :created_at, null: false                    # first observed; no updated_at on this hot table
    end
    add_index :alleles, :allele_hash, unique: true
    add_index :alleles, [:assembly_accession, :chromosome_accession, :pos]

    create_table :samples do |t|
      t.references :analysis_run, null: false, foreign_key: { on_delete: :cascade }
      t.string  :name,    null: false                        # from the VCF #CHROM line / TSV column prefix
      t.integer :ordinal, null: false                        # column order within the submission
      t.string  :family_id
      t.string  :pedigree_role                               # proband|mother|father|sibling|other|null
      t.boolean :affected                                    # null = unknown, for segregation
      t.string  :sex                                         # for sex-chromosome ploidy
      t.timestamps
    end
    add_index :samples, [:analysis_run_id, :ordinal], unique: true
    add_index :samples, [:analysis_run_id, :family_id]

    # High-volume (× samples). No timestamps by design — sized for trio WGS.
    create_table :variant_calls do |t|
      t.references :analysis_run, null: false, foreign_key: { on_delete: :cascade }
      t.references :sample,       null: false, foreign_key: { on_delete: :cascade }
      t.references :allele,       null: false, foreign_key: true

      t.string  :genotype                                    # raw GT: 0/1, 1|1, ./.
      t.string  :zygosity                                    # hom_ref|het|hom_alt|hemi|missing
      t.boolean :phased, default: false, null: false
      t.integer :depth
      t.integer :genotype_quality
      t.integer :allele_depth_ref
      t.integer :allele_depth_alt
      t.float   :vaf
      t.string  :phred_likelihoods                           # PL
      t.string  :phase_set                                   # PhaseID — proves comp-het in trans
      t.jsonb   :format_fields, default: {}, null: false     # long tail of FORMAT keys
    end
    add_index :variant_calls, [:analysis_run_id, :allele_id]
    add_index :variant_calls, [:sample_id, :allele_id], unique: true

    # High-volume (one per variant per run). Site-level QC + derived state. Per-site
    # fields (FILTER/DP/VQSLOD/FS/QD/MQ) have no home on the per-sample variant_calls.
    create_table :run_variants do |t|
      t.references :analysis_run, null: false, foreign_key: { on_delete: :cascade }
      t.references :allele,       null: false, foreign_key: true

      # Site QC
      t.string  :filter_status
      t.integer :site_depth
      t.float   :qual
      t.float   :vqslod
      t.float   :fs
      t.float   :qd
      t.float   :mq
      t.float   :mq_rank_sum
      t.float   :read_pos_rank_sum
      t.float   :gq_mean
      t.string  :culprit
      t.boolean :multi_allelic, default: false, null: false
      t.text    :original_key                                # Original_VCFKEY

      # Derived
      t.string  :inheritance                                 # per study_design; see Stage B
      t.float   :pp_dnm                                      # DeNovoGear posterior, when available
      t.string  :dng_confidence
      t.integer :first_pass_ordinal                          # earliest pass that surfaced it; null = never

      t.jsonb   :extra, default: {}, null: false             # unmapped source columns, never dropped
    end
    add_index :run_variants, [:analysis_run_id, :allele_id], unique: true
    add_index :run_variants, [:analysis_run_id, :first_pass_ordinal]
    add_index :run_variants, [:analysis_run_id, :inheritance]
  end
end
