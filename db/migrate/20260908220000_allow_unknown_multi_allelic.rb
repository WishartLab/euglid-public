# `run_variants.multi_allelic` gets a third state: nobody looked (F1/F1b).
#
# The column was `null: false, default: false`, so every row asserted an answer.
# On a normalized file the fact is not in the row — bcftools splits multi-allelic
# sites into one record per ALT, and the pre-split record survives only in the
# `OLD_REC` INFO tag that `--old-rec-tag` writes. That flag landed in bcftools
# 1.16. Below it, and on any host where normalization ran without it, the ingest
# fell back to counting this row's ALTs, found one, and wrote **false** — a
# definite "this site was not multi-allelic" about a site nobody examined.
#
# That is the exact failure this pipeline is being remediated for, in a column
# rather than in a catalog: an absence rendered as a negative answer. A filter
# reading `multi_allelic eq false` then matches every row of a normalized file
# regardless of what the caller actually submitted.
#
# NULL is the honest value, and the run stops publishing the field at all so the
# cascade reports NOT EVALUATED rather than filtering on a guess.
#
# Existing rows are left as they are. They were written by a pipeline that could
# not tell the two cases apart, so `false` there means the same thing it always
# did — which is to say, not necessarily anything. Backfilling them to NULL would
# discard the ones that are genuinely correct, and there is no way to tell which.
class AllowUnknownMultiAllelic < ActiveRecord::Migration[8.0]
  def up
    change_column_null :run_variants, :multi_allelic, true
  end

  def down
    # Reversible only by choosing an answer for the rows that have none, and false
    # is the answer that caused the problem. Named rather than silently applied.
    execute "UPDATE run_variants SET multi_allelic = FALSE WHERE multi_allelic IS NULL"
    change_column_null :run_variants, :multi_allelic, false
  end
end
