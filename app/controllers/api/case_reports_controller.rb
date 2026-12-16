# A run's research report (docs/VARIANT_PIPELINE.md, "Case reports"): drafted by
# one reviewer, approved by another, read as a PDF.
#
# Reads follow the run's own access (JobAuthorization), so a share link opens
# the report as it opens the run. A reader who is not a reviewer — a share-link
# collaborator, an owner without the role — sees approved versions only: a draft
# is the reviewers' working copy, not a report. Every write needs the reviewer
# role, and CaseReportVersion holds the rest (only the drafter edits, a
# different reviewer approves, an approved version never changes).
class Api::CaseReportsController < Api::BaseController
  # Session-authenticated writes, so forgery protection is on, as for assessments.
  before_action :verify_authenticity_token
  before_action :load_run
  before_action :require_reviewer!, only: %i[create update submit approve return_version]
  before_action :load_version, except: %i[show create]

  rescue_from CaseReportVersion::NotAllowed do |e|
    render json: { error: e.message }, status: :unprocessable_entity
  end
  rescue_from ActiveRecord::RecordInvalid do |e|
    render json: { error: e.record.errors.full_messages.to_sentence }, status: :unprocessable_entity
  end

  # GET /api/analysis_runs/:analysis_run_id/report
  def show
    report = @run.case_report
    render json: {
      report: report && report_json(report),
      can_start: reviewer? && report&.open_version.nil?,
      # What a reviewer may report: the variants a reviewer has classified.
      selectable: reviewer? ? selectable_json : [],
      research_use: CaseReportContent::RESEARCH_USE
    }
  end

  # POST /api/analysis_runs/:analysis_run_id/report/versions
  #
  # Starts the report, or its next version once every earlier one is approved.
  # A new version starts from the last one's selection and conclusion.
  def create
    report = @run.case_report || @run.create_case_report!(created_by_user_id: current_user.id.to_s)
    if (open = report.open_version)
      return render json: { error: "Version #{open.number} is still #{open.status}; finish it before starting another." },
                    status: :conflict
    end

    previous = report.versions.last
    findings, others = previous ? [ previous.finding_allele_ids, previous.other_allele_ids ] : default_selection
    version = report.versions.create!(
      number: (previous&.number || 0) + 1, stage: stage_param || previous&.stage || CaseReportVersion::PRELIMINARY,
      drafted_by_user_id: current_user.id.to_s, amendment_reason: params[:amendment_reason].presence,
      conclusion: previous&.conclusion, finding_allele_ids: findings, other_allele_ids: others
    )
    render json: { version: version_json(version) }, status: :created
  rescue ActiveRecord::RecordNotUnique
    render json: { error: "Another reviewer started a version at the same moment; reload to see it." }, status: :conflict
  end

  # PATCH /api/analysis_runs/:analysis_run_id/report/versions/:number
  def update
    attributes = {}
    attributes[:stage] = stage_param if params.key?(:stage)
    attributes[:conclusion] = params[:conclusion].to_s if params.key?(:conclusion)
    attributes[:amendment_reason] = params[:amendment_reason].to_s.presence if params.key?(:amendment_reason)
    attributes[:finding_allele_ids] = reportable(params[:finding_allele_ids]) if params.key?(:finding_allele_ids)
    attributes[:other_allele_ids] = reportable(params[:other_allele_ids]) - attributes.fetch(:finding_allele_ids, @version.finding_allele_ids) if params.key?(:other_allele_ids)
    @version.edit!(current_user, attributes)
    render json: { version: version_json(@version) }
  end

  # POST .../versions/:number/submit — freezes what the report says.
  def submit
    @version.submit!(current_user, CaseReportContent.build(@version))
    render json: { version: version_json(@version) }
  end

  # POST .../versions/:number/approve — by a reviewer other than the drafter.
  def approve
    @version.approve!(current_user)
    CaseReportPdfJob.perform_async(@version.id)
    render json: { version: version_json(@version) }
  end

  # POST .../versions/:number/return — back to the drafter, with what to change.
  def return_version
    @version.return!(current_user, params[:comment])
    render json: { version: version_json(@version) }
  end

  # GET .../versions/:number/preview — the report as HTML.
  def preview
    render html: CaseReportRenderer.html(@version).html_safe, content_type: "text/html"
  end

  # GET .../versions/:number/pdf — the PDF rendered at approval.
  def pdf
    return render json: { error: "Only an approved version has a PDF." }, status: :conflict unless @version.approved?
    if @version.pdf_path.blank? || !File.file?(@version.pdf_path)
      return render json: { error: @version.pdf_error.presence || "The PDF is still being rendered.", rendering: @version.pdf_error.blank? },
                    status: :conflict
    end

    send_file @version.pdf_path, type: "application/pdf", disposition: "attachment",
                                 filename: "euglid-report-run#{@run.id}-v#{@version.number}.pdf"
  end

  private

  def load_run
    @run = AnalysisRun.find_by(id: params[:analysis_run_id])
    return render_not_found("Analysis run") unless authorized_for_job?(@run&.job)

    protect_job_response!
  end

  def load_version
    @version = @run.case_report&.versions&.find { |v| v.number == params[:number].to_i }
    render_not_found("Report version") unless @version && visible?(@version)
  end

  def reviewer? = current_user&.reviewer? == true

  def visible?(version) = reviewer? || version.approved?

  def stage_param
    value = params[:stage].to_s
    CaseReportVersion::STAGES.include?(value) ? value : nil
  end

  # Only variants a reviewer has classified in this run are reported.
  def reportable(ids)
    wanted = Array(ids).map(&:to_i).uniq
    assessed = VariantAssessment.current.where(analysis_run_id: @run.id, allele_id: wanted).pluck(:allele_id).to_set
    wanted.select { |id| assessed.include?(id) }
  end

  # A first version reports what reviewers called pathogenic or likely
  # pathogenic, and lists the rest they classified as other variants reviewed.
  def default_selection
    current = VariantAssessment.current.where(analysis_run_id: @run.id).order(:asserted_at)
    findings = current.select { |a| %w[pathogenic likely_pathogenic].include?(a.classification) }.map(&:allele_id).uniq
    [ findings, current.map(&:allele_id).uniq - findings ]
  end

  def selectable_json
    current = VariantAssessment.current.where(analysis_run_id: @run.id).order(:asserted_at).index_by(&:allele_id)
    return [] if current.empty?

    rows = VariantRows.json(@run, @run.run_variants.where(allele_id: current.keys).includes(:allele).to_a)
    rows.map do |row|
      annotation = row[:annotation] || {}
      { allele_id: row[:allele_id], gene: annotation["gene_symbol"] || annotation["cnv_gene_symbols"],
        label: "#{row[:chrom]}:#{row[:pos]} #{row[:ref].to_s.first(12)}>#{row[:alt].to_s.first(12)}",
        hgvs: [ annotation["vep_hgvsc"], annotation["vep_hgvsp"] ].compact.map { |h| h.split(":").last }.join(" ").presence,
        classification: current[row[:allele_id]].classification }
    end
  end

  def report_json(report)
    versions = report.versions.select { |v| visible?(v) }
    emails = User.where(id: versions.flat_map { |v| [ v.drafted_by_user_id, v.approved_by_user_id, v.returned_by_user_id ] }.compact.uniq)
                 .pluck(:id, :email).to_h { |id, email| [ id.to_s, email ] }
    { id: report.id, versions: versions.map { |v| version_json(v, emails) } }
  end

  def version_json(version, emails = nil)
    emails ||= User.where(id: [ version.drafted_by_user_id, version.approved_by_user_id, version.returned_by_user_id ].compact)
                   .pluck(:id, :email).to_h { |id, email| [ id.to_s, email ] }
    drafter = version.drafter?(current_user)
    {
      number: version.number, stage: version.stage, status: version.status,
      conclusion: version.conclusion, amendment_reason: version.amendment_reason,
      finding_allele_ids: version.finding_allele_ids, other_allele_ids: version.other_allele_ids,
      drafted_by: emails[version.drafted_by_user_id.to_s], submitted_at: version.submitted_at&.iso8601,
      approved_by: emails[version.approved_by_user_id.to_s], approved_at: version.approved_at&.iso8601,
      returned_by: emails[version.returned_by_user_id.to_s], returned_at: version.returned_at&.iso8601,
      return_comment: version.return_comment, content_sha256: version.content_sha256,
      pdf_ready: version.approved? && version.pdf_path.present?, pdf_error: version.pdf_error,
      can_edit: drafter && version.editable?,
      can_review: reviewer? && !drafter && version.submitted?
    }
  end
end
