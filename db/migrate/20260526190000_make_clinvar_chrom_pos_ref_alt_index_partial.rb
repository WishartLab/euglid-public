class MakeClinvarChromPosRefAltIndexPartial < ActiveRecord::Migration[8.0]
  # ClinVar occasionally contains variants with very long ref/alt alleles
  # (large indels — alleles can be thousands of bases). A standard btree
  # index entry can hold at most ~2704 bytes (1/3 of an 8 KB page), so
  # inserting such a row blows up with:
  #   PG::ProgramLimitExceeded: index row size 2960 exceeds btree version 4 maximum 2704
  #   for index "idx_clinvar_chrom_pos_ref_alt"
  #
  # The composite (chrom, pos, ref, alt) index is used purely for data
  # integrity (uniqueness) — no query plan in the app depends on it; the
  # in-memory `index_by` over `where(chrom: ...)` results uses
  # idx_clinvar_chrom_pos. ClinVar's true canonical unique key is
  # variation_id, which is separately enforced by
  # index_clinvar_variants_on_variation_id.
  #
  # Make the unique index PARTIAL so it skips rows whose ref or alt is
  # too large to be indexed. Those rows are still inserted, still
  # queryable by chrom/pos, and still uniqued at the variation_id level.

  REF_ALT_BYTE_LIMIT = 2000

  def up
    remove_index :clinvar_variants, name: "idx_clinvar_chrom_pos_ref_alt"
    add_index :clinvar_variants, %i[chrom pos ref alt],
              name: "idx_clinvar_chrom_pos_ref_alt",
              unique: true,
              where: "octet_length(ref) <= #{REF_ALT_BYTE_LIMIT} AND octet_length(alt) <= #{REF_ALT_BYTE_LIMIT}"
  end

  def down
    remove_index :clinvar_variants, name: "idx_clinvar_chrom_pos_ref_alt"
    # Intentionally do NOT recreate the un-partial unique index here.
    # Once the table has any oversized variants, the full unique index
    # cannot be built without first deleting those rows, so a clean
    # rollback isn't possible. If you really need the old shape back,
    # delete the oversized rows first, then `add_index` manually.
  end
end
