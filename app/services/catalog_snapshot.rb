# Which version of every catalog produced this run's answers.
#
# An eTable is a claim about someone's genome, and a claim nobody can tie to the
# data behind it is not checkable. The receipt already names the filter sets, their
# definition hashes and the pipeline version — everything the *code* was — and
# said nothing about the catalogs, which is the half that actually changes.
# "PM2 declined" means one thing against gnomAD v4.1 and another against v4.2, and
# the table read identically either way.
#
# Two kinds of catalog, and they date differently.
#
# **Database-backed** — ClinVar protein changes, UniProt features, the reference
# knowledge. Every loader stamps one `created_at` across the batch it writes, so
# the newest row *is* the load date. Reported as that, and as a row count, because
# a date without a count cannot distinguish a full load from a truncated one.
#
# **File-backed** — gnomAD, dbNSFP, ANNOVAR, VEP and the interval catalogs. These
# never enter Postgres; the bioservice reports what it read in each source's
# `catalog` field, and that string is already on the run. Copied through rather
# than re-derived: asking the service again would report what it holds *now*,
# which is the question nobody is asking of a finished run.
#
# **What this is not.** It records what was read, not whether it was right. A
# catalog rebuilt in place under the same filename reports the same string, and
# nothing here would notice.
class CatalogSnapshot
  # Table-backed catalogs, in the order a reader would ask about them.
  TABLES = {
    "clinvar_protein_changes" => "ClinvarProteinChange",   # E4 — PS1, PM5, PM1
    "protein_features" => "ProteinFeature",                # E5 — PM1 functional sites
    "gene_panels" => "GenePanel"
  }.freeze

  # Stage receipts on the run that carry per-source catalog detail.
  SOURCE_RECEIPTS = %w[_annotate].freeze

  def self.for(run) = new(run).to_h

  def initialize(run)
    @run = run
  end

  # Stages that read a database-backed catalog, and the key their receipt
  # stamps its release under (X4).
  RELEASE_STAGES = {
    "_clinvar" => "release", "_clinvar_protein" => "release", "_protein_features" => "release",
    "_gene_evidence" => "releases", "_clinvar_evidence" => "releases"
  }.freeze
  PREDATES_STAMPING = "not recorded: this run predates release stamping".freeze

  def to_h
    {
      # What this run read, as each stage stamped it when it ran. The two
      # sections after it describe the tables as they stand at export time,
      # which a later reload changes; this one does not.
      "releases" => releases,
      "loaded" => tables,
      "reference_knowledge" => reference_knowledge,
      "annotation_sources" => annotation_sources,
      # F14's fingerprint of the source configuration that answered. Where a run
      # was served from the per-allele cache, this is the only statement of which
      # catalogs those cached payloads came from.
      "annotation_snapshot" => @run.tool_versions.dig("_annotate", "cache", "snapshot")
    }.compact_blank
  end

  private

  def tables
    TABLES.each_with_object({}) do |(label, model_name), out|
      model = model_name.safe_constantize
      next unless model&.table_exists?

      count = model.count
      next if count.zero?

      out[label] = { "rows" => count, "loaded_at" => model.maximum(:created_at)&.utc&.iso8601 }
    end
  end

  # One entry per source rather than one for the table: HPO's gene-phenotype
  # annotations and ClinGen's dosage ratings are loaded separately and a reader
  # asking "how old is PP4's evidence" wants the first, not the newest of both.
  def reference_knowledge
    return {} unless ReferenceEvidenceRecord.table_exists?

    ReferenceEvidenceRecord.group(:source)
                           .pluck(Arel.sql("source, COUNT(*), MAX(created_at)"))
                           .to_h { |source, count, at| [ source, { "rows" => count, "loaded_at" => at&.utc&.iso8601 } ] }
  end

  def annotation_sources
    SOURCE_RECEIPTS.each_with_object({}) do |key, out|
      Hash(@run.tool_versions.dig(key, "sources")).each do |name, status|
        detail = status["catalog"].presence || status["detail"].presence
        release = status["release"].presence
        detail = [ release, detail ].compact.join(" — ") if release
        # A source that could not run has no catalog to name, and saying so is the
        # point: it is why a field is missing rather than empty.
        out[name] = status["status"] == "ok" ? detail : "#{status['status']}: #{status['reason']}"
      end
    end
  end

  def releases
    RELEASE_STAGES.each_with_object({}) do |(stage, key), out|
      receipt = @run.tool_versions[stage]
      next unless receipt.is_a?(Hash) && receipt["status"] == "complete"

      stamped = receipt[key]
      label = stage.delete_prefix("_")
      if stamped.nil?
        out[label] = PREDATES_STAMPING
      elsif key == "releases"
        stamped.each { |source, release| out[source] = release.is_a?(Hash) ? release["version"] : release }
      else
        out[label] = stamped.is_a?(Hash) ? stamped["version"] : stamped
      end
    end
  end
end
