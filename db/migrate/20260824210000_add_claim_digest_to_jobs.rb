# A per-browser handle on your own submissions.
#
# `submitter_key` cannot do this job. It is an HMAC of the client IP, which is
# right for throttling — bucketing abuse by network is exactly what it is for —
# and wrong for identity: a university egress address is shared by thousands of
# people, so a submissions list keyed on it would hand every visitor the index
# of everyone else's uploads.
#
# The digest, not the token. The token lives only in a signed httpOnly cookie on
# the submitter's browser; a dump of this table hands over nothing usable.
class AddClaimDigestToJobs < ActiveRecord::Migration[8.0]
  def change
    add_column :jobs, :claim_digest, :string
    add_index :jobs, [ :claim_digest, :created_at ]
  end
end
