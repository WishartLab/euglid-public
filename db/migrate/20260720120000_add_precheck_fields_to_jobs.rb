# FASTA submissions now pause for user confirmation between matching and
# comparison: the bioservice streams the scan stats it computes while reading the
# upload, ranks the reference candidates, and stops; the user picks one before
# minimap2 runs.
#
# `precheck_state` is a plain string rather than a value on the `job_status` enum
# on purpose. A paused job is still `status: "running"` — from the pipeline's
# point of view it *is* in flight, just blocked on an external input — so every
# existing consumer (Job.active/finished, the per-IP throttle, the admin filters,
# JOB_STATUS_LABELS in JobStatusPage.jsx) keeps working untouched. A 7th enum
# value would be in neither Job.active nor Job.finished and would fall through
# all of them silently. This mirrors `comparison_status` above.
#
# `scan_stats` and `match_candidates` are jsonb rather than discrete columns
# because — unlike genomes.adenine_count, which Api::Internal::GenomesController
# #nearest_actg runs range predicates on — they are written every couple of
# seconds, read once by one component, and never queried, aggregated, or indexed.
class AddPrecheckFieldsToJobs < ActiveRecord::Migration[8.0]
  def change
    add_column :jobs, :precheck_state,           :string, default: "none", null: false
    add_column :jobs, :awaiting_confirmation_at, :datetime
    add_column :jobs, :scan_stats,               :jsonb
    add_column :jobs, :match_candidates,         :jsonb
    add_column :jobs, :upload_purged_at,         :datetime

    # Partial: the reaper only ever scans for paused jobs, which are a tiny
    # fraction of the table.
    add_index :jobs, :precheck_state,
              where: "precheck_state = 'awaiting_confirmation'",
              name: "index_jobs_awaiting_confirmation"
  end
end
