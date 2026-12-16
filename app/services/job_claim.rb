# The secret that lets an anonymous submitter find their own jobs again.
#
# A random token minted on first submission, kept in a signed httpOnly cookie,
# and stored on the job only as a SHA-256 digest. Deliberately unlike
# JobSubmitterKey, which derives from the client IP: that is the right shape for
# an abuse bucket and the wrong shape for identity, because everyone behind one
# NAT shares it.
#
# What this is not: authentication. Anyone holding the cookie is the submitter as
# far as this system is concerned, and clearing cookies loses the jobs. That is
# the honest deal for a tool that takes anonymous uploads, and it is why signing
# in — which writes jobs.user_id — is the durable option and the one to require
# before the system holds identifiable data.
class JobClaim
  COOKIE = :euglid_claim
  TTL = 1.year
  TOKEN_BYTES = 32

  def initialize(cookies)
    @cookies = cookies
  end

  # The digest for the current browser, minting a token if this is its first
  # submission. Only call this when about to record ownership — a bare read must
  # not set a cookie on someone who is only browsing.
  def digest!
    digest_of(token || mint!)
  end

  # The digest for an existing token, or nil. Used by every read: a visitor with
  # no token owns nothing, and asking must not give them one.
  def digest
    value = token
    value && digest_of(value)
  end

  def forget!
    @cookies.delete(COOKIE)
  end

  private

  def token
    @cookies.signed[COOKIE].presence
  end

  def mint!
    value = SecureRandom.urlsafe_base64(TOKEN_BYTES)
    @cookies.signed[COOKIE] = {
      value: value,
      expires: TTL.from_now,
      httponly: true,
      same_site: :lax,
      secure: Rails.env.production?
    }
    value
  end

  def digest_of(value) = Digest::SHA256.hexdigest(value)
end
