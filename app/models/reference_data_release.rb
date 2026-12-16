# Published in the same transaction as a reference-source replacement. Older
# imports have no receipt: their upstream version remains unknown, not inferred
# from whichever download happens to be on disk today.
class ReferenceDataRelease < ApplicationRecord
  validates :source, :sha256, :record_count, :imported_at, presence: true
  validates :source, uniqueness: true

  # Said in the receipt where a catalog was loaded before its loader recorded
  # releases. Words rather than a blank, so "unknown" is never read as "none".
  NOT_RECORDED = "not recorded: loaded before releases were recorded".freeze

  def self.record!(source:, version:, record_count:, sha256:)
    find_or_initialize_by(source: source).update!(
      version: version.presence, sha256: sha256, record_count: record_count,
      imported_at: Time.current
    )
  end

  # What a run stage copies onto its own receipt at the moment it reads the
  # catalog (X4). The table holds the release loaded *now*; a receipt has to say
  # which one this run read, so it is stamped onto the run rather than looked up
  # when the receipt is shown, which would credit an old run with a later reload.
  def self.stamp(*sources)
    rows = where(source: sources.flatten.map(&:to_s)).index_by(&:source)
    sources.flatten.map(&:to_s).to_h do |source|
      row = rows[source]
      next [ source, { "version" => NOT_RECORDED } ] if row.nil?

      [ source, { "version" => row.version.presence || "not stated by the source file",
                  "loaded_at" => row.imported_at.utc.iso8601,
                  "sha256" => row.sha256.to_s.first(12) }.compact ]
    end
  end
end
