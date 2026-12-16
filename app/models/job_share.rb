# A read-only capability link for one completed submission.
#
# Only the SHA-256 digest reaches the database. The raw 256-bit token is
# returned once when a link is created, then lives solely in the URL held by the
# owner and recipients. Creating a new link removes the previous permission so
# there is always one clear switch for stopping access and at most one row per
# job, even if an owner repeatedly replaces a link.
class JobShare < ApplicationRecord
  TOKEN_BYTES = 32
  TOKEN_PATTERN = /\A[A-Za-z0-9_-]{43}\z/
  DEFAULT_LIFETIME = 7.days
  SHAREABLE_JOB_TYPES = %w[file vcf_file annotated_table eukaryote_vcf].freeze

  class NotShareable < StandardError; end

  belongs_to :job

  validates :token_digest,
            presence: true,
            uniqueness: true,
            format: { with: /\A\h{64}\z/ }
  validates :expires_at, presence: true

  scope :unrevoked, -> { where(revoked_at: nil) }

  def active?(at: Time.current)
    revoked_at.nil? && expires_at > at
  end

  def revoke!(at: Time.current)
    update!(revoked_at: at) if revoked_at.nil?
  end

  def self.shareable?(job, at: Time.current)
    return false unless job&.completed?
    return false unless SHAREABLE_JOB_TYPES.include?(job.job_type)
    return false if PublicResults.public_job?(job)
    # A replay holds nothing of its own; the stored run it opens is public.
    return false if SampleReplay.replay?(job)

    retention_expiry = JobRetention.expires_at(job)
    retention_expiry.nil? || retention_expiry > at
  end

  # Returns [record, raw_token]. The token is intentionally unrecoverable after
  # this call. A replacement removes the older permission under the job row
  # lock, including a concurrently-created one. The changed row id also cuts off
  # recipients who already exchanged the old URL for an access cookie.
  def self.issue!(job, at: Time.current)
    raw_token = nil
    share = job.with_lock do
      unless shareable?(job, at: at)
        raise NotShareable, "Only retained, completed submission results can be shared"
      end

      retention_expiry = JobRetention.expires_at(job)
      expires_at = [ at + DEFAULT_LIFETIME, retention_expiry ].compact.min
      unless expires_at > at
        raise NotShareable, "This submission has reached the end of its retention period"
      end

      # urlsafe_base64 takes (n, padding) POSITIONALLY. `padding: false` passes a
      # Hash, which is truthy, so padding stayed on and every token came out 44
      # characters ending in '=' — rejected by TOKEN_PATTERN, so no link this
      # feature issued could ever be redeemed.
      raw_token = SecureRandom.urlsafe_base64(TOKEN_BYTES, false)
      job.job_shares.delete_all
      job.job_shares.create!(token_digest: token_digest(raw_token), expires_at: expires_at)
    end

    [ share, raw_token ]
  end

  def self.find_active_by_token(raw_token, at: Time.current)
    return nil unless TOKEN_PATTERN.match?(raw_token.to_s)

    find_by(token_digest: token_digest(raw_token))&.then do |share|
      share if share.active?(at: at)
    end
  end

  def self.token_digest(raw_token)
    Digest::SHA256.hexdigest(raw_token.to_s)
  end
  private_class_method :token_digest
end
