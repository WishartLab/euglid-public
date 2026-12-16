# How long a finished submission is kept.
#
# Anonymous submissions are held for a week. The only thing tying one to a person
# is a cookie on their browser: there is nobody to ask before removing it, nobody
# who can be told it is going, and after a week almost certainly nobody who still
# wants it. Holding it indefinitely means an upload directory nobody can reach
# and nobody will claim — which is how this server filled its data disk in July
# 2026 (see docs/SECURITY.md).
#
# A signed-in submission is the durable case. It keeps the longer sweep that has
# always applied, rather than becoming permanent: unbounded growth on a box that
# has already run out of disk once is a decision to make deliberately, not a side
# effect of adding accounts. Set ACCOUNT_JOB_RETENTION_DAYS=0 to turn it off.
#
# Only *finished* work is reaped, and the clock starts at `completed_at`. A job
# that is still running is never in scope however old it is.
module JobRetention
  module_function

  def anonymous_window = window_from("ANONYMOUS_JOB_RETENTION_DAYS", 7)

  def account_window = window_from("ACCOUNT_JOB_RETENTION_DAYS", 30)

  # nil for a job that will not be removed on a timer — either it has not
  # finished, or its class of retention is disabled.
  def expires_at(job)
    return nil if job.completed_at.blank?
    return nil if PublicResults.public_job?(job)

    window = window_for(job)
    return nil if window.nil?

    job.completed_at + window
  end

  def window_for(job) = job.user_id.present? ? account_window : anonymous_window

  # The one-line summary pages print, from the configured windows, so a page
  # cannot go on promising "7 days" after the environment says otherwise.
  def sentence
    anonymous = anonymous_window ? "for #{anonymous_window.inspect}" : "indefinitely"
    return "Results are kept #{anonymous}." if anonymous_window == account_window

    account = account_window ? account_window.inspect : "indefinitely"
    "Results are kept #{anonymous}, or #{account} for a signed-in account."
  end

  # nil rather than 0.days, so "keep forever" cannot be confused with "expired
  # the moment it finished" by a caller doing arithmetic.
  def window_from(name, default_days)
    days = ENV.fetch(name, default_days).to_i
    days.positive? ? days.days : nil
  end
end
