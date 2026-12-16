# Reading a job over HTTP requires owning it (see JobAuthorization).
#
# Ownership for an anonymous submitter is a random token in a *signed* cookie, so
# a spec cannot just assign a plain string — the app would fail to verify it and
# read nil. The throwaway TestRequest below exists to do the signing: its cookie
# jar produces exactly the value a browser would send back.
#
# Deliberately explicit rather than a default hidden in a factory: a spec that
# exercises the guard has to be able to create an *unowned* job, and a default
# that quietly made every job readable would hide the regression this exists for.
module JobOwnershipHelpers
  # Puts a claim cookie in this example's session and returns the digest the app
  # will look for, so a spec can create an owned job without going through the
  # upload endpoint.
  def claim_as!(token = SecureRandom.urlsafe_base64(32))
    jar = ActionDispatch::TestRequest.create.cookie_jar
    jar.signed[JobClaim::COOKIE] = token
    cookies[JobClaim::COOKIE] = jar[JobClaim::COOKIE]
    Digest::SHA256.hexdigest(token)
  end

  # The digest for a token this browser does *not* hold — for asserting that a
  # stranger is refused.
  def foreign_claim_digest = Digest::SHA256.hexdigest(SecureRandom.urlsafe_base64(32))
end

RSpec.configure do |config|
  config.include JobOwnershipHelpers, type: :request
end
