# The submitter's own way back to an anonymous submission, from any browser.
#
# An anonymous submission is owned by a cookie (JobClaim), so clearing cookies or
# changing computer used to lose it. The private link is that ownership as a URL:
# it is shown from the moment the job is submitted, and opening it gives a browser
# the same control as the one that submitted, deletion included. It is not a share
# link (JobShare), which is read-only, revocable and meant for someone else.
#
# The token is the job's signed id: an HMAC under the application's secret, so
# nothing is stored for it and a copy of the database opens nothing. It can be
# shown to the submitter again at any time, and it stops working when the
# submission is deleted.
module JobPrivateLink
  PURPOSE = :private_link

  module_function

  # Anonymous submissions only. One made while signed in belongs to the account,
  # and signing in is the way back to it: a link would be a way round the sign-in.
  # An unowned job has no link either, so a deleted submission's stops at once.
  def available?(job)
    job.present? && !job.reference? && job.user_id.blank? && job.claim_digest.present? &&
      !PublicResults.public_job?(job)
  end

  def token(job) = job.signed_id(purpose: PURPOSE)

  def find(token)
    job = Job.find_signed(token.to_s, purpose: PURPOSE)
    job if available?(job)
  end
end
