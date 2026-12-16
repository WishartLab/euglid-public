# The dry run behind `rake variants:references:tool_plan`: for every complete
# non-human genome (the genomes add_all builds bundles for), where it sits in
# NCBI's taxonomy and which registered annotation tools would apply to it, with
# the reason for each that would not. It reads the database and writes nothing.
class VariantToolPlan
  Row = Data.define(:genome, :placement, :bundle, :verdicts)

  STATE_LABELS = {
    applies: "applies",
    not_for_genome: "not for this genome",
    unavailable: "unavailable",
    at_build: "at bundle build"
  }.freeze
  LIST_NAMES_UP_TO = 10

  attr_reader :rows, :tools

  # only: accessions. group: a TaxonGroups::GROUPS key, or "unplaced".
  def initialize(tools: VariantAnnotationTools.all, only: [], group: nil)
    @tools = tools
    @filtered = only.any? || group.present?
    genomes = Genome.where(status: "complete").order(:genome_name, :accession_number)
    genomes = genomes.where(accession_number: only) if only.any?
    genomes = genomes.reject { |genome| VariantReferenceBackfill.human?(genome.organism_id, genome.accession_number, genome.genome_name) }
    bundles = latest_ready_bundles(genomes.map(&:id))
    @rows = genomes.filter_map do |genome|
      placement = TaxonGroups.for(genome)
      next if group.present? && (placement.group || "unplaced") != group

      bundle = bundles[genome.id]
      Row.new(genome: genome, placement: placement, bundle: bundle,
              verdicts: tools.to_h { |tool| [ tool.key, VariantAnnotationTools.verdict(tool, placement, bundle) ] })
    end
  end

  def summary
    lines = [ "Annotation tools for #{count(rows.size)} complete non-human genome#{'s' unless rows.size == 1} " \
              "(#{count(rows.count(&:bundle))} with a ready variant bundle)", "" ]
    lines << format("%-26s %8s %14s", "Group", "Genomes", "Ready bundles")
    by_group = rows.group_by { |row| row.placement.label }
    (TaxonGroups::GROUPS.values + [ "Unplaced" ]).each do |label|
      members = by_group.fetch(label, [])
      next if members.empty? && label == "Unplaced"

      lines << format("%-26s %8s %14s", label, count(members.size), count(members.count(&:bundle)))
    end

    tools.each do |tool|
      lines << ""
      lines << "#{tool.name} [#{tool.key}] (#{tool.status.tr('_', ' ')}, #{tool.required ? 'required: its failure fails the job' : 'optional: its failure is recorded, the job finishes'})"
      lines << "  for #{tool.audience}#{"; needs #{tool.needs.join(', ')}" if tool.needs.any?}"
      verdicts = rows.map { |row| [ row, row.verdicts.fetch(tool.key) ] }
      STATE_LABELS.each do |state, label|
        matching = verdicts.select { |_, verdict| verdict.state == state }
        next if matching.empty?

        lines << format("  %-20s %6s  %s", label, count(matching.size), breakdown(state, matching))
      end
    end

    lines.concat(warnings)
    lines.join("\n")
  end

  def write_tsv(io)
    io.puts([ "accession", "genome", "taxid", "group", "basis", "lineage", "bundle", *tools.map(&:key) ].join("\t"))
    rows.each do |row|
      cells = tools.map do |tool|
        verdict = row.verdicts.fetch(tool.key)
        [ STATE_LABELS.fetch(verdict.state), verdict.reason || verdict.note ].compact.join(": ")
      end
      io.puts([ row.genome.accession_number, row.genome.genome_name, row.genome.organism_id, row.placement.label,
                row.placement.basis, row.placement.reason || row.placement.outline, row.bundle&.id || "-", *cells ]
                .map { |cell| cell.to_s.tr("\t\n", "  ") }.join("\t"))
    end
  end

  private

  def latest_ready_bundles(genome_ids)
    VariantReferenceBundle.where(genome_id: genome_ids, status: "ready").where.not(digest: nil).order(:id)
                          .index_by(&:genome_id)
  end

  # Who a state covers: the genomes by name when there are few, otherwise by
  # group, or by the bundle's answer for :unavailable and :applies with notes.
  def breakdown(state, matching)
    return names(matching) if matching.size <= LIST_NAMES_UP_TO && state != :at_build
    return tally(matching.map { |_, verdict| verdict.note }) if state == :unavailable

    tally(matching.map { |row, _| row.placement.label })
  end

  def names(matching)
    matching.map { |row, _| row.genome.genome_name.presence || row.genome.accession_number }.join(", ")
  end

  def tally(labels)
    labels.tally.sort_by { |label, size| [ -size, label.to_s ] }.map { |label, size| "#{label}: #{count(size)}" }.join(", ")
  end

  # Registry entries that match no genome are most often a misspelt name. Only
  # checked over the whole set: a filtered run would flag every other group.
  def warnings
    lines = []
    unless @filtered
      names = rows.flat_map { |row| row.placement.names }.to_set
      taxon_ids = rows.map { |row| row.placement.taxon_id }.to_set
      tools.reject(&:for_all?).each do |tool|
        Array(tool.applies_to["taxa"]).reject { |name| names.include?(name) }.each do |name|
          lines << "  #{tool.key}: taxon #{name} matches no genome (misspelt, or not an NCBI name?)"
        end
        Array(tool.applies_to["taxon_ids"]).reject { |id| taxon_ids.include?(id) }.each do |id|
          lines << "  #{tool.key}: taxid #{id} matches no genome"
        end
      end
    end
    rows.reject { |row| row.placement.placed? }.each do |row|
      lines << "  #{row.genome.accession_number}: unplaced, so only tools for every genome apply (#{row.placement.reason})"
    end
    lines.any? ? [ "", "Check:", *lines ] : []
  end

  def count(number) = ActiveSupport::NumberHelper.number_to_delimited(number)
end
