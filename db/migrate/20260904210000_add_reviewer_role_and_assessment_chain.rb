# F7: the confirm half of "suggest + human confirms".
#
# Two changes, both about who may speak and whether the record can lie.
#
# `users.reviewer` is a separate grant from `admin`. Admin is operator access —
# queues, dashboards, other people's jobs — and the set of people who should
# restart Sidekiq is not the set of people qualified to classify a variant. Admin
# implies reviewer (see User#reviewer?) because an operator locked out of their
# own tooling is a worse failure than an over-broad grant, but the reverse never
# holds.
#
# The unique index on `supersedes_id` is what makes the assessment chain linear.
# The model already says a change is a new row pointing at the one it replaces,
# and `current` is "not yet superseded" — but with two reviewers submitting
# against the same predecessor, both new rows point at it, `has_one
# :superseded_by` returns whichever the planner reached first, and BOTH new rows
# answer `current`. An allele would then carry two live, contradictory
# classifications with nothing on screen to say so. Postgres is the only place
# that can refuse that race; a Rails-side check loses it every time.
class AddReviewerRoleAndAssessmentChain < ActiveRecord::Migration[8.0]
  def up
    add_column :users, :reviewer, :boolean, null: false, default: false

    remove_index :variant_assessments, :supersedes_id
    # Partial: NULL is the head of every chain, so unsuperseded rows must not
    # compete with each other for the one NULL slot a plain unique index allows.
    add_index :variant_assessments, :supersedes_id, unique: true,
              where: "supersedes_id IS NOT NULL",
              name: "index_variant_assessments_on_supersedes_id"
  end

  def down
    remove_index :variant_assessments, name: "index_variant_assessments_on_supersedes_id"
    add_index :variant_assessments, :supersedes_id
    remove_column :users, :reviewer
  end
end
