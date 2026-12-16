# The annotation tools config/variant_annotation_tools.yml registers for the
# other-eukaryote VCF pipeline, and whether each applies to a reference genome.
#
# A verdict is decided from two things: where the genome sits in NCBI's
# taxonomy (TaxonGroups), and what its ready variant bundle recorded when it was
# built (whether EVA was attached, whether it has protein-coding transcripts).
# Without a ready bundle, what only a bundle can answer is left "at bundle
# build" rather than guessed.
#
# The registry is checked when it is read: a misspelt group, an unknown need or
# a tool marked in_pipeline that the bioservice does not run is an error naming
# the tool, not a tool that silently applies to nothing.
class VariantAnnotationTools
  PATH = Rails.root.join("config/variant_annotation_tools.yml")
  STATUSES = %w[in_pipeline planned].freeze
  TARGETS = %w[groups taxa taxon_ids].freeze
  NEEDS = %w[eva_release protein_coding].freeze
  KEYS = %w[name purpose status required applies_to needs source].freeze
  # The tools bioservice/pipelines/eukaryote_vcf.py runs: normalization, SnpEff,
  # and the bundle's catalogues through SnpSift (EVA's is `eva`).
  IMPLEMENTED = %w[normalization snpeff eva].freeze

  class InvalidRegistry < StandardError; end

  Tool = Data.define(:key, :name, :purpose, :status, :required, :applies_to, :needs, :source) do
    def planned? = status == "planned"
    def for_all? = applies_to == "all"

    # "Magnoliopsida", "Vertebrates, Fungi", "taxid 3702": who the tool is for.
    def audience
      return "every genome" if for_all?

      parts = []
      parts << Array(applies_to["groups"]).map { |key| TaxonGroups::GROUPS.fetch(key) }.join(", ") if applies_to["groups"]
      parts << Array(applies_to["taxa"]).join(", ") if applies_to["taxa"]
      if (ids = applies_to["taxon_ids"])
        parts << (ids.size == 1 ? "taxid #{ids.first}" : "#{ids.size} species (taxids #{ids.join(', ')})")
      end
      parts.join("; ")
    end
  end

  # state: :applies, :not_for_genome (its taxonomy), :unavailable (its bundle
  # answered no), :at_build (no ready bundle yet to answer). `note` is a short
  # label the report counts by; `reason` is the sentence for one genome.
  Verdict = Data.define(:state, :reason, :note) do
    def applies? = state == :applies
  end

  def self.all(path = PATH)
    document = YAML.safe_load_file(path)
    tools = document.is_a?(Hash) ? document["tools"] : nil
    raise InvalidRegistry, "#{path} has no tools" unless tools.is_a?(Hash) && tools.any?

    tools.map { |key, spec| build(key.to_s, spec) }
  end

  def self.build(key, spec)
    fail_on = ->(message) { raise InvalidRegistry, "tool #{key}: #{message}" }
    fail_on.call("is not a mapping") unless spec.is_a?(Hash)
    unknown = spec.keys - KEYS
    fail_on.call("unknown keys #{unknown.join(', ')}") if unknown.any?
    %w[name purpose].each { |field| fail_on.call("needs a #{field}") unless spec[field].is_a?(String) && spec[field].present? }
    fail_on.call("status must be one of #{STATUSES.join(', ')}") unless STATUSES.include?(spec["status"])
    fail_on.call("required must be true or false") unless [ true, false ].include?(spec["required"])
    if spec["status"] == "in_pipeline" && !IMPLEMENTED.include?(key)
      fail_on.call("is marked in_pipeline, but the bioservice runs only #{IMPLEMENTED.join(', ')}")
    end
    fail_on.call("a planned tool cannot be required") if spec["status"] == "planned" && spec["required"]
    needs = Array(spec["needs"])
    fail_on.call("unknown needs #{(needs - NEEDS).join(', ')}") if (needs - NEEDS).any?

    Tool.new(key: key, name: spec["name"], purpose: spec["purpose"], status: spec["status"], required: spec["required"],
             applies_to: applies_to(spec["applies_to"], fail_on), needs: needs.freeze, source: spec["source"])
  end
  private_class_method :build

  def self.applies_to(value, fail_on)
    return "all" if value == "all"
    fail_on.call("applies_to must be all or a mapping of #{TARGETS.join(', ')}") unless value.is_a?(Hash) && value.any?
    unknown = value.keys - TARGETS
    fail_on.call("applies_to has unknown keys #{unknown.join(', ')}") if unknown.any?
    value.each do |target, list|
      fail_on.call("applies_to.#{target} must be a non-empty list") unless list.is_a?(Array) && list.any?
    end
    groups = Array(value["groups"]) - TaxonGroups::GROUPS.keys
    fail_on.call("unknown groups #{groups.join(', ')}; known: #{TaxonGroups::GROUPS.keys.join(', ')}") if groups.any?
    fail_on.call("taxa must be NCBI names") unless Array(value["taxa"]).all? { |name| name.is_a?(String) && name.present? }
    fail_on.call("taxon_ids must be integers") unless Array(value["taxon_ids"]).all?(Integer)
    value.transform_values(&:freeze).freeze
  end
  private_class_method :applies_to

  # Whether `tool` applies to the genome placed at `placement`, given its ready
  # bundle (nil when it has none).
  def self.verdict(tool, placement, bundle)
    unless for_genome?(tool, placement)
      where = placement.placed? ? "is in #{placement.label} (#{placement.outline})" : "is unplaced: #{placement.reason}"
      return Verdict.new(state: :not_for_genome, note: placement.label,
                         reason: "#{tool.name} is for #{tool.audience}; this genome #{where}")
    end

    notes = []
    tool.needs.each do |need|
      answer = need_answer(need, bundle)
      return answer unless answer.applies?

      notes << answer.note if answer.note
    end
    Verdict.new(state: :applies, reason: nil, note: notes.join("; ").presence)
  end

  def self.for_genome?(tool, placement)
    return true if tool.for_all?

    target = tool.applies_to
    Array(target["groups"]).any? { |key| placement.in_group?(key) } ||
      Array(target["taxa"]).any? { |name| placement.includes?(name) } ||
      Array(target["taxon_ids"]).include?(placement.taxon_id)
  end
  private_class_method :for_genome?

  def self.need_answer(need, bundle)
    case need
    when "eva_release" then eva_answer(bundle)
    when "protein_coding" then protein_answer(bundle)
    end
  end
  private_class_method :need_answer

  def self.eva_answer(bundle)
    unless bundle
      return Verdict.new(state: :at_build, note: "no ready bundle",
                         reason: "decided when the bundle is built: EVA must publish a release for the paired GenBank assembly")
    end

    outcome = bundle.metadata["known_variants"].to_s
    if Array(bundle.metadata["sources"]).any? { |source| source["name"] == "eva" }
      Verdict.new(state: :applies, reason: nil, note: outcome.presence || "attached")
    elsif outcome.start_with?("not attached")
      Verdict.new(state: :unavailable, note: "EVA publishes no release for the paired assembly",
                  reason: "bundle #{bundle.id}: #{outcome}")
    else
      Verdict.new(state: :unavailable, note: "bundle built without asking for EVA",
                  reason: "bundle #{bundle.id} was built without asking for EVA; " \
                          "variants:references:add ASSEMBLY=#{bundle.assembly_accession} REBUILD=1 EVA=1 asks")
    end
  end
  private_class_method :eva_answer

  def self.protein_answer(bundle)
    unless bundle
      return Verdict.new(state: :at_build, note: "no ready bundle",
                         reason: "decided when the bundle is built: its annotation must have protein-coding transcripts")
    end

    count = bundle.metadata.dig("validation", "protein_sequences")
    if count.nil?
      Verdict.new(state: :unavailable, note: "bundle does not record its protein-coding transcripts",
                  reason: "bundle #{bundle.id} does not record how many protein-coding transcripts it has")
    elsif count.to_i.positive?
      Verdict.new(state: :applies, reason: nil, note: nil)
    else
      Verdict.new(state: :unavailable, note: "no protein-coding transcripts",
                  reason: "bundle #{bundle.id}'s annotation has no protein-coding transcripts")
    end
  end
  private_class_method :protein_answer
end
