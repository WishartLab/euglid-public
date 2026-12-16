# Who may see a job's data.
#
# The variant surface is wide — the canonical read API, the legacy viewer's nine
# endpoints, and the job status page — and until now every one of them was open.
# `job_id` is 48 bits of entropy, which is a speed bump, not a control. This is
# the single predicate all of them ask.
#
# Six ways in, in descending durability:
#
#   public result  a configured, completed demonstration job, or the stored
#                  run of a sample input (PublicResults). Read-only: this
#                  exception never grants confirm/cancel.
#   admin          operator access, the same bypass /admin and the write guards
#                  already use.
#   owning user    `jobs.user_id`, set at submit time when the submitter was
#                  signed in. This is the only one that survives a change of
#                  network, and it is what patient data needs.
#   claim token    a random secret in a signed httpOnly cookie, stored on the
#                  job as a digest. The only handle an anonymous submitter has,
#                  so a GIAB demo still needs no account. Per-browser, so it
#                  survives a change of network and — unlike the IP fingerprint
#                  it replaced — is not shared with everyone behind the same NAT.
#   private link   the same ownership as a URL (JobPrivateLink), so an anonymous
#                  submitter who cleared their cookies or changed computer can
#                  get back. Grants what the claim token grants, for one job.
#   share link     an owner-created, expiring, revocable read-only capability.
#                  Opening it exchanges the bearer URL for an encrypted cookie;
#                  it never grants confirm, cancel, or another share link.
#
# submitter_key is deliberately *not* one of these. It is an HMAC of the client
# IP, which is the right bucket for throttling and the wrong one for identity: a
# university egress address covers thousands of people, and granting reads on it
# meant any of them could open a colleague's job if they learned the id.
#
# A blank claim_digest is unowned, not a wildcard: blank-matches-blank would hand
# every job created before this column existed to whoever asked first. Those jobs
# are readable by administrators only, which is the correct answer for records
# whose owner the system genuinely cannot identify.
module JobAuthorization
  extend ActiveSupport::Concern

  private

  def authorized_for_job?(job)
    return false if job.nil?
    return true if PublicResults.public_job?(job)
    return true if job_share_access.authorizes?(job)

    authorized_to_manage_job?(job)
  end

  # Public examples are a read exception, never ownership. Keeping the write
  # predicate separate prevents a visitor from cancelling or confirming the
  # shared result merely because everyone may view it.
  def authorized_to_manage_job?(job)
    return false if job.nil?
    return true if current_user&.admin?
    return false if PublicResults.public_job?(job)
    return true if job.user_id.present? && job.user_id == current_user&.id

    return true if job.claim_digest.present? && job.claim_digest == job_claim.digest

    job_link_access.authorizes?(job)
  end

  # What a visitor sees when a job page will not open for them. It is the same
  # whether the job never existed, was deleted on schedule, or belongs to another
  # browser or account: a message that told those apart would show which job ids
  # are real. So it names every cause and the ways in instead.
  def job_unavailable_message
    "This job cannot be opened here: it was submitted from another browser or account, " \
      "or it has been deleted. A submission opens only in the browser or account that " \
      "submitted it, through its private link, or through a share link its submitter creates with " \
      "Share on the results page. " \
      "#{JobRetention.sentence}"
  end

  def job_claim
    @job_claim ||= JobClaim.new(cookies)
  end

  def job_link_access
    @job_link_access ||= JobLinkAccess.new(cookies)
  end

  def job_share_access
    @job_share_access ||= JobShareAccess.new(cookies)
  end

  # Where a finished submission's results are read.
  def result_path_for(job)
    job.file? ? results_path(job.job_id) : variant_path(job.job_id)
  end

  # Result and status pages contain private submitted data. The share bootstrap
  # gets the same policy as defence in depth (its token stays in a URL fragment
  # and is therefore never part of an HTTP referrer in the first place).
  def protect_job_response!
    response.headers["Cache-Control"] = "private, no-store"
    response.headers["Pragma"] = "no-cache"
    response.headers["Referrer-Policy"] = "no-referrer"
    response.headers["X-Robots-Tag"] = "noindex, nofollow, noarchive"
  end

  # The same union GET /api/jobs/mine returns, for the header badge.
  #
  # Rendered server-side so a visitor who has never submitted costs zero API
  # calls — the header mounts on every page, and polling for a list that is
  # always empty is the kind of waste nobody notices until it is in the logs.
  # `digest`, never `digest!`: rendering a page must not mint a claim token.
  def own_jobs
    scopes = []
    scopes << Job.where(user_id: current_user.id) if current_user
    digest = job_claim.digest
    scopes << Job.where(claim_digest: digest) if digest.present?
    # Opened here through their private links (JobPrivateLink.available?).
    linked = job_link_access.ids
    scopes << Job.where(id: linked, user_id: nil).where.not(claim_digest: nil) if linked.any?
    return Job.none if scopes.empty?

    Job.where(id: scopes.map { |scope| scope.select(:id) }.reduce(:or))
  end

  # The abuse bucket, not an identity. Still IP-derived on purpose: throttling
  # wants to count a network, and a per-browser token would be trivially reset.
  def submitter_key
    @submitter_key ||= JobSubmitterKey.generate(request.remote_ip)
  end
end
