# The short-lived browser handoff behind a share link.
#
# Opening /share#token posts the fragment once and stores only the share row id
# in an encrypted, httpOnly cookie. Existing result viewers can then make their
# normal same-origin API requests without copying the secret into every URL.
# Every read re-checks revocation and expiry in PostgreSQL.
class JobShareAccess
  COOKIE = :euglid_job_share

  def initialize(cookies)
    @cookies = cookies
  end

  def grant!(share)
    @cookies.encrypted[COOKIE] = {
      value: share.id,
      expires: share.expires_at,
      httponly: true,
      same_site: :lax,
      secure: Rails.env.production?
    }
  end

  def authorizes?(job)
    share_id = @cookies.encrypted[COOKIE]
    return false if share_id.blank?

    job.job_shares.find_by(id: share_id)&.active? || false
  rescue ActiveSupport::MessageEncryptor::InvalidMessage
    false
  end
end
