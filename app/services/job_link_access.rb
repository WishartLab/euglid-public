# The submissions this browser has opened through their private links.
#
# Opening /open#token posts the fragment once and adds the job to an encrypted,
# httpOnly cookie, so the result pages make their ordinary requests without the
# secret in any URL (as JobShareAccess does for share links). Every read asks
# JobPrivateLink again, so a deleted submission is closed here too.
class JobLinkAccess
  COOKIE = :euglid_job_links
  TTL = 30.days
  # The oldest link is dropped beyond this; opening it again brings it back.
  MAX_JOBS = 50

  def initialize(cookies)
    @cookies = cookies
  end

  def grant!(job)
    @cookies.encrypted[COOKIE] = {
      value: [ job.id, *ids ].uniq.first(MAX_JOBS),
      expires: TTL.from_now,
      httponly: true,
      same_site: :lax,
      secure: Rails.env.production?
    }
  end

  def authorizes?(job) = ids.include?(job.id) && JobPrivateLink.available?(job)

  def ids = Array(@cookies.encrypted[COOKIE]).grep(Integer)

  def forget!
    @cookies.delete(COOKIE)
  end
end
