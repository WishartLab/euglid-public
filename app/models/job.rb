class Job < ApplicationRecord
  enum :job_type,        { reference: "reference", file: "file", vcf_file: "vcf_file",
                           annotated_table: "annotated_table", eukaryote_vcf: "eukaryote_vcf" }
  enum :status,          { pending: "pending", queued: "queued", running: "running",
                           completed: "completed", failed: "failed", cancelled: "cancelled" }
  enum :annotation_mode, { reference_annotation: "reference", abinitio: "abinitio" }, prefix: true

  # Reference selection for browser FASTA submissions (see
  # AddPrecheckFieldsToJobs). A browser upload is "scanning" while the
  # bioservice ranks the references, then "auto_selected" once Rails has taken
  # the top candidate (ReferenceSelection), or "declined" if it was cancelled.
  # Until 2026-11-18 the user chose the reference: those jobs paused at
  # "awaiting_confirmation" and ended "confirmed" or "expired", values that
  # remain on their rows.
  # Deliberately NOT an `enum`: that would generate Job.confirmed / job.confirmed!
  # right next to the `status` enum's completed/failed, which reads as if they
  # were the same state machine.
  PRECHECK_NONE          = "none".freeze
  PRECHECK_SCANNING      = "scanning".freeze
  PRECHECK_AUTO_SELECTED = "auto_selected".freeze
  PRECHECK_AWAITING      = "awaiting_confirmation".freeze
  PRECHECK_CONFIRMED     = "confirmed".freeze
  PRECHECK_DECLINED      = "declined".freeze
  PRECHECK_EXPIRED       = "expired".freeze
  PRECHECK_IN_FLIGHT     = [ PRECHECK_SCANNING, PRECHECK_AWAITING ].freeze

  # A variant submission (VCF or annotated table) ingested into the canonical
  # schema produces one AnalysisRun. DB-level FK already cascades; this makes the
  # run reachable from the job and keeps Rails-level teardown consistent.
  has_one :analysis_run, dependent: :destroy
  belongs_to :variant_reference_bundle, optional: true
  has_many :eukaryote_variant_selections, dependent: :destroy
  has_many :job_shares, dependent: :destroy
  # A FASTA submission's Helixer de novo prediction (HelixerPrediction).
  has_one :helixer_prediction, dependent: :destroy
  # A sample submission that opened a stored run instead of running (SampleReplay).
  belongs_to :replay_of, class_name: "Job", optional: true

  before_validation :assign_job_id, on: :create

  validates :job_type, presence: true
  validates :job_id,   presence: true, uniqueness: true

  ACTIVE_STATUSES = %i[pending queued running].freeze

  scope :active,   -> { where(status: ACTIVE_STATUSES) }
  scope :finished, -> { where(status: [ :completed, :failed, :cancelled ]) }
  scope :recent,   -> { order(created_at: :desc) }
  scope :awaiting_confirmation, -> { where(precheck_state: PRECHECK_AWAITING) }

  # Row-level counterpart to the `active` scope, so the submissions list can
  # label a job without a second query per row.
  def active? = ACTIVE_STATUSES.include?(status.to_sym)

  # Whether the results page has anything to show: the job finished, and a FASTA
  # job's comparison with its reference is no longer being built. Until then the
  # results address sends the visitor to the status page (/jobs/:job_id), which
  # shows the queue or the progress and moves on to the results by itself, the
  # same rule JobStatusPage follows. A sample replay is ready once its stages
  # have played (SampleReplay).
  def results_ready?
    completed? && !%w[pending running].include?(comparison_status) && !SampleReplay.replaying?(self)
  end

  # Total and active for a set of jobs, in one query, for the header badge.
  #
  # Lives here because it turns on a detail of this model that is easy to get
  # silently wrong: `group(:status).count` keys a PG enum column by String, so
  # slicing with the symbols in ACTIVE_STATUSES would match nothing and quietly
  # report zero running jobs forever.
  def self.count_summary(relation)
    counts = relation.group(:status).count
    {
      total: counts.values.sum,
      active: counts.slice(*ACTIVE_STATUSES.map(&:to_s)).values.sum
    }
  end

  # A browser FASTA submission: the bioservice streams its scan statistics and
  # hands back the ranked references for Rails to select from. Other jobs
  # (rake, the JSON API, specs, every VCF upload) stay at "none" and the
  # bioservice selects the top reference itself.
  def precheck_gated?
    precheck_state != PRECHECK_NONE
  end

  # Parked on the retired confirmation gate (before 2026-11-18), until
  # SelectParkedReferencesJob selects its top candidate.
  def awaiting_confirmation?
    precheck_state == PRECHECK_AWAITING
  end

  # Gated and no reference selected yet: still scanning, or parked.
  def awaiting_precheck?
    PRECHECK_IN_FLIGHT.include?(precheck_state)
  end

  # The uploaded FASTA was deleted after its comparison was built. The
  # comparison artifacts survive; genome_file_path still records where the
  # upload used to live.
  def upload_purged?
    upload_purged_at.present?
  end

  private

  def assign_job_id
    self.job_id ||= "job_#{SecureRandom.hex(6)}"
  end
end
