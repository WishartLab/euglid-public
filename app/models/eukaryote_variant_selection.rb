require "digest"

# A saved filter over one other-eukaryote result. The bioservice applies it to the
# result's Parquet tables on every read, so it is usable as soon as it is saved;
# the filtered VCF download is the one thing prepared in the background
# (EukaryoteVariantExportJob), tracked by the export_* columns.
class EukaryoteVariantSelection < ApplicationRecord
  EXPORT_STATUSES = %w[none queued running completed failed].freeze

  belongs_to :job
  validates :status, inclusion: { in: %w[queued running completed failed] }
  validates :export_status, inclusion: { in: EXPORT_STATUSES }
  validates :filter_digest, presence: true, uniqueness: { scope: :job_id }

  # Typed, bounded predicates shared by the table and its downloadable VCF.
  # Never accept tool command lines or executable filter expressions from a browser.
  def self.normalize_filters(raw)
    values = raw.to_h.stringify_keys
    allowed = %w[contig start end gene impact impacts consequence sample min_depth min_gq pass_only]
    raise ArgumentError, "Unknown filter" if (values.keys - allowed).any?

    values.each_with_object({}) do |(key, value), out|
      next if value.nil? || value == ""
      # The representative impacts the results page's legend shows. Every tier is no
      # filter at all, so it is left out and the selection matches the unfiltered one.
      if key == "impacts"
        shown = normalize_impacts(value)
        out[key] = shown unless shown == IMPACTS
        next
      end
      out[key] = case key
      when "start", "end", "min_depth", "min_gq"
        number = Integer(value.to_s, 10)
        raise ArgumentError, "#{key} is out of range" unless number.between?(key.in?(%w[start end]) ? 1 : 0, 2**31 - 1)
        number
      when "pass_only"
        raise ArgumentError, "pass_only must be boolean" unless [ true, false, "true", "false" ].include?(value)
        value == true || value == "true"
      else
        raise ArgumentError, "#{key} is too long" unless value.is_a?(String) && value.bytesize <= 200
        value
      end
    end.sort.to_h.tap do |filters|
      raise ArgumentError, "Select a contig for a coordinate range" if (filters["start"] || filters["end"]) && !filters["contig"]
      raise ArgumentError, "End precedes start" if filters["end"] && filters["start"] && filters["end"] < filters["start"]
      raise ArgumentError, "Select a sample for genotype quality filters" if (filters["min_depth"] || filters["min_gq"]) && !filters["sample"]
      if filters["impact"] && !IMPACTS.include?(filters["impact"])
        raise ArgumentError, "Unknown predicted impact"
      end
    end
  end

  IMPACTS = %w[HIGH MODERATE LOW MODIFIER].freeze

  # At least one tier, each known, in the legend's order.
  def self.normalize_impacts(value)
    names = Array(value)
    raise ArgumentError, "impacts must be a list of predicted impacts" unless names.all?(String)
    raise ArgumentError, "Unknown predicted impact" unless (names - IMPACTS).empty?
    raise ArgumentError, "Show at least one predicted impact" if names.empty?

    IMPACTS & names
  end
  private_class_method :normalize_impacts

  # The filters as the bioservice's EukaryoteFilters reads them: no false switches.
  def query_filters
    filters.reject { |_key, value| value == false }
  end

  def export_ready?
    export_status == "completed" && export_path.present? && File.file?(export_path) && File.file?("#{export_path}.csi")
  end
end
