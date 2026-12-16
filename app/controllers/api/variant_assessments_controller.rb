# The confirm half of "suggest + human confirms" (F7).
#
# AcmgEvidence proposes criteria from the annotations on an allele and computes a
# class from them. Nothing downstream reads that as a finding, and until this
# controller existed there was nowhere for a finding to go: the table, the model
# and the immutable supersedes chain were all built, and four services named
# `variant_assessments` in their comments as where the authoritative call lives,
# while no route could write one.
#
# Three rules the endpoint enforces rather than trusts:
#
# 1. **Create only.** No update, no destroy. A change of mind is a new row
#    pointing at the one it replaces, so the history of a classification survives
#    the person who changed it. This is the property that makes a recorded
#    assessment usable as evidence about a case months later.
# 2. **The criteria are the reviewer's, and so is the class.** The class defaults
#    to Table 5 over the codes they confirmed. They may depart from it — ACMG
#    expects a curator to — but a departure requires a written rationale, because
#    a classification that disagrees with its own evidence and says nothing about
#    why is the single most misleading thing this table could hold.
# 3. **A stale view cannot silently overwrite.** Recording over an existing live
#    assessment requires naming it. A reviewer who never saw a colleague's call
#    is refused with that call in the response, rather than replacing it.
class Api::VariantAssessmentsController < Api::BaseController
  # Api::BaseController turns forgery protection off for the read API and the
  # bioservice's shared-secret endpoints. This one is a session-authenticated
  # write, which is exactly the shape CSRF attacks a browser: without this, any
  # page a signed-in reviewer visits could post a classification as them.
  before_action :verify_authenticity_token
  before_action :load_run
  before_action :require_reviewer!, only: %i[create preview]

  # GET /api/analysis_runs/:analysis_run_id/assessments
  #
  # Live assessments for the run; `?allele_id=` narrows to one, `?history=true`
  # returns the superseded rows too.
  def index
    scope = VariantAssessment.where(analysis_run_id: @run.id)
    scope = scope.where(allele_id: params[:allele_id]) if params[:allele_id].present?
    scope = scope.current unless params[:history].to_s == "true"

    render json: {
      assessments: scope.order(:allele_id, :asserted_at).map { |a| assessment_json(a) }
    }
  end

  # POST /api/analysis_runs/:analysis_run_id/assessments
  def create
    allele_id = params[:allele_id].to_i
    # Not merely "does this allele exist" — does it exist *in this run*. An
    # assessment names a run, and one recorded against a variant that run never
    # called would be an assertion about a patient nobody looked at.
    unless @run.run_variants.exists?(allele_id: allele_id)
      return render_not_found("Variant")
    end

    combined = AcmgCombiner.from_codes(criteria_param)
    unless combined.unrecognized.empty?
      return render_error("Not ACMG/AMP evidence codes: #{combined.unrecognized.join(', ')}",
                          status: :unprocessable_entity)
    end

    computed = VariantAssessment::FROM_COMBINER.fetch(combined.classification)
    chosen = params[:classification].presence || computed
    unless VariantAssessment::CLASSIFICATIONS.include?(chosen)
      return render_error("Unknown classification: #{chosen}", status: :unprocessable_entity)
    end
    if chosen != computed && params[:rationale].to_s.strip.empty?
      return render_error(
        "#{chosen} departs from the #{computed} these criteria combine to — " \
        "a rationale is required to record it.", status: :unprocessable_entity)
    end

    predecessor, conflict = resolve_predecessor(allele_id)
    return conflict if conflict

    assessment = VariantAssessment.new(
      allele_id: allele_id, analysis_run: @run, classification: chosen,
      criteria: criteria_param, condition: params[:condition].presence,
      inheritance_asserted: params[:inheritance_asserted].presence,
      rationale: params[:rationale].presence, supersedes: predecessor,
      author_user_id: current_user.id, asserted_at: Time.current
    )
    return render_error(assessment.errors.full_messages.to_sentence,
                        status: :unprocessable_entity) unless assessment.save

    render json: { assessment: assessment_json(assessment) }, status: :created
  rescue ActiveRecord::RecordNotUnique
    # Two reviewers superseded the same row at once and Postgres kept one. The
    # loser is not an error to log and swallow — their reading was of a record
    # that is no longer live, so they are told, with the row that won.
    render json: { error: "Another reviewer recorded an assessment while you were writing yours.",
                   current: current_json(params[:allele_id].to_i) }, status: :conflict
  end

  # GET /api/analysis_runs/:analysis_run_id/assessments/elsewhere?allele_id=
  #
  # The same allele's live assessments in the viewer's other runs: what this
  # lab already concluded about the variant, beside this patient. Read-only, and
  # each stays its own run's (a variant benign in one proband is not thereby
  # benign in the next; VariantAssessment.current_for).
  #
  # Only runs the viewer owns, or every run for an admin. A share link or a
  # claim cookie opens one job; it must not open what the lab recorded on others.
  def elsewhere
    allele_id = params[:allele_id].to_i
    return render_not_found("Variant") unless @run.run_variants.exists?(allele_id: allele_id)
    unless current_user
      return render json: { assessments: [], reason: "Sign in to see this variant's assessments in your other runs." }
    end

    runs = AnalysisRun.where.not(id: @run.id)
    runs = runs.joins(:job).where(jobs: { user_id: current_user.id }) unless current_user.admin?
    found = VariantAssessment.current.where(allele_id: allele_id, analysis_run_id: runs.select(:id))
                             .includes(analysis_run: :job).order(asserted_at: :desc).limit(50)
    render json: {
      assessments: found.map do |assessment|
        assessment_json(assessment).merge(
          run: { id: assessment.analysis_run_id, job_id: assessment.analysis_run.job&.job_id,
                 created_at: assessment.analysis_run.created_at&.iso8601 }
        )
      end
    }
  end

  # POST /api/analysis_runs/:analysis_run_id/assessments/preview
  #
  # Table 5 over a set of codes, with nothing written. The panel needs to show a
  # reviewer where their selection lands *before* they commit it, and the only
  # alternative — reimplementing the combining rules in JavaScript — is a second
  # copy of the table that would drift from the Ruby one invisibly, because both
  # numbers always look plausible.
  def preview
    render json: { combined: AcmgCombiner.from_codes(criteria_param).to_h }
  end

  private

  def load_run
    @run = AnalysisRun.find_by(id: params[:analysis_run_id])
    return render_not_found("Analysis run") unless authorized_for_job?(@run&.job)

    protect_job_response!
  end

  def criteria_param
    Array(params[:criteria]).map { |code| code.to_s.strip }.reject(&:empty?)
  end

  # Returns [predecessor, error_response]. Exactly one is meaningful.
  #
  # The rule is that a reviewer must have seen what they are replacing. Silently
  # linking to whatever happens to be live would let a panel opened an hour ago
  # bury a colleague's classification without either of them noticing.
  def resolve_predecessor(allele_id)
    live = VariantAssessment.current_for(allele_id, @run.id).order(:asserted_at).last
    named = params[:supersedes_id].presence&.to_i

    return [ nil, nil ] if live.nil? && named.nil?

    if live.nil?
      return [ nil, stale("The assessment you are replacing has already been superseded.", allele_id) ]
    end
    if named != live.id
      return [ nil, stale("This variant already carries an assessment you have not seen.", allele_id) ]
    end

    [ live, nil ]
  end

  def stale(message, allele_id)
    render json: { error: message, current: current_json(allele_id) }, status: :conflict
  end

  def current_json(allele_id)
    live = VariantAssessment.current_for(allele_id, @run.id).order(:asserted_at).last
    live && assessment_json(live)
  end

  def assessment_json(assessment)
    combined = assessment.combined
    {
      id: assessment.id,
      allele_id: assessment.allele_id,
      classification: assessment.classification,
      criteria: assessment.criteria,
      condition: assessment.condition,
      inheritance_asserted: assessment.inheritance_asserted,
      rationale: assessment.rationale,
      asserted_at: assessment.asserted_at&.iso8601,
      supersedes_id: assessment.supersedes_id,
      author: author_label(assessment),
      # Both, always. A reader who sees only the stored class cannot tell a
      # routine call from one its own evidence does not support.
      combined_classification: VariantAssessment::FROM_COMBINER[combined.classification],
      overrides_combination: assessment.overrides_combination?
    }
  end

  # Who classified it, to the people who can act on that. A share link is a
  # read-only capability handed to a collaborator; it should not also disclose the
  # account names of a lab's reviewers, so it gets "a reviewer" and the identity
  # stays with the people who hold one.
  def author_label(assessment)
    return nil unless current_user&.reviewer?

    User.find_by(id: assessment.author_user_id)&.email
  end
end
