class ApplicationController < ActionController::Base
  include JobAuthorization

  helper_method :own_job_counts

  # Only allow modern browsers supporting webp images, web push, badges, import maps, CSS nesting, and CSS :has.
  allow_browser versions: :modern

  private

  # Two integers for the header badge, in one query. Cached per request because
  # the layout renders the header once but nothing stops a view asking again.
  def own_job_counts
    @own_job_counts ||= Job.count_summary(own_jobs)
  end

  # A sample submission that replayed a stored run (SampleReplay) opens that
  # run's results; if it is gone, the visitor gets the usual unavailable notice.
  def redirect_to_stored_run(job, path_helper)
    stored = SampleReplay.results_target(job)
    return redirect_to(root_path, alert: job_unavailable_message) unless stored

    redirect_to public_send(path_helper, stored.job_id)
  end

  # Use as a `before_action` to restrict a controller to admins. Requires the
  # user to be signed in first; non-admins get a 404 so admin tooling does not
  # advertise its existence.
  def require_admin!
    authenticate_user!
    return if current_user&.admin?

    head :not_found
  end

  # Use as a `before_action` to restrict an action to reviewers — the people who
  # may record an ACMG assessment (F7). Admin implies reviewer; see User#reviewer?.
  #
  # Answers 403, not the 404 `require_admin!` uses, and the difference is
  # deliberate. Admin tooling hides because knowing /admin exists is itself worth
  # something to an attacker. A reviewer gate protects a run the caller has
  # already been authorized to read, so there is nothing left to conceal — and a
  # signed-in owner who is simply not a reviewer needs to be told that, rather
  # than shown a 404 that reads as "your data is gone".
  def require_reviewer!
    authenticate_user!
    return if current_user&.reviewer?

    render json: { error: "Recording an assessment requires a reviewer role." },
           status: :forbidden
  end
end
