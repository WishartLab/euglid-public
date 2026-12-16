# Building and inspecting gene panels.
#
# Helpers live in a module rather than as bare `def`s in the namespace so they do
# not leak onto Object, and constants are read inside task bodies so this file
# parses before eager loading.
module GenePanelTaskSupport
  module_function

  # The eight HPO terms the neonatal-encephalopathy workflow this pipeline
  # reproduces uses to scope its gene list.
  NEWGS_TERMS = %w[
    HP:0006789 HP:0001992 HP:0001298 HP:0001250
    HP:0011097 HP:0200134 HP:0004359 HP:0004337
  ].freeze

  def report(result)
    panel = result.panel
    puts "#{panel.slug}  (#{panel.source})"
    puts "  #{panel.name}"
    puts "  genes:  #{result.genes}"
    puts "  terms:  #{result.seeds.size} seed#{'s' if result.seeds.size != 1}" \
         "#{" expanded to #{result.terms_expanded}" if result.terms_expanded > result.seeds.size}"
    puts "  built:  #{panel.built_at&.iso8601}"
  end
end

namespace :gene_panels do
  desc "Build a panel from HPO terms (SLUG= NAME= TERMS=HP:0001250,... [EXPAND=0])"
  task build_hpo: :environment do
    terms = ENV["TERMS"].to_s.split(",").map(&:strip).reject(&:empty?)
    if terms.empty?
      abort "TERMS is required, e.g. TERMS=HP:0001250,HP:0001298"
    end
    slug = ENV["SLUG"].presence || abort("SLUG is required")

    result = GenePanelBuilder.from_hpo(
      slug: slug,
      name: ENV["NAME"].presence || slug.tr("_", " ").capitalize,
      description: ENV["DESCRIPTION"].presence,
      terms: terms,
      expand_descendants: ENV["EXPAND"] != "0"
    )
    GenePanelTaskSupport.report(result)
  end

  desc "Build the neonatal-encephalopathy panel from the published HPO term set"
  task build_newgs: :environment do
    result = GenePanelBuilder.from_hpo(
      slug: "newgs_neonatal_encephalopathy",
      name: "Neonatal encephalopathy (NeWGS)",
      description: "Genes annotated to the eight HPO terms used to scope the " \
                   "neonatal-encephalopathy trio WGS workflow, expanded over the " \
                   "HPO is_a hierarchy.",
      terms: GenePanelTaskSupport::NEWGS_TERMS,
      expand_descendants: ENV["EXPAND"] != "0"
    )
    GenePanelTaskSupport.report(result)
  end

  desc "Build a panel from an explicit gene list (SLUG= NAME= GENES=A,B,C or FILE=path)"
  task build_genes: :environment do
    genes = if ENV["FILE"].present?
      File.readlines(ENV["FILE"]).map { |l| l.split(/[\t,]/).first.to_s.strip }
    else
      ENV["GENES"].to_s.split(",")
    end
    genes = genes.map(&:strip).reject { |g| g.empty? || g.start_with?("#") }
    abort "GENES or FILE is required" if genes.empty?
    slug = ENV["SLUG"].presence || abort("SLUG is required")

    result = GenePanelBuilder.from_genes(
      slug: slug,
      name: ENV["NAME"].presence || slug.tr("_", " ").capitalize,
      description: ENV["DESCRIPTION"].presence,
      genes: genes
    )
    GenePanelTaskSupport.report(result)
  end

  desc "List the panels available to filter on"
  task list: :environment do
    panels = GenePanel.order(:slug)
    if panels.empty?
      puts "no panels built — see `rake -T gene_panels`"
      next
    end
    panels.each do |p|
      puts format("  %-34s %6d genes  %-7s %s",
                  p.slug, p.gene_count, p.source, p.built_at&.strftime("%Y-%m-%d") || "")
    end
  end

  desc "Show one panel's genes (SLUG=, LIMIT=40, DIRECT=1 for seed-annotated only)"
  task show: :environment do
    slug = ENV["SLUG"].presence || abort("SLUG is required")
    panel = GenePanel.find_by(slug: slug) || abort("no panel #{slug.inspect}")

    members = panel.gene_panel_members
    members = members.where("evidence ->> 'direct' = 'true'") if ENV["DIRECT"] == "1"
    total = members.count

    puts "#{panel.slug} — #{panel.name}"
    puts "  #{panel.description}" if panel.description.present?
    puts "  definition: #{panel.definition.to_json}"
    puts "  #{total} gene#{'s' if total != 1}#{' annotated directly to a seed term' if ENV['DIRECT'] == '1'}"
    members.order(Arel.sql("(evidence ->> 'annotation_count')::int DESC NULLS LAST"))
           .limit((ENV["LIMIT"] || 40).to_i)
           .each do |m|
      puts format("    %-16s %4s annotations  %s",
                  m.gene_symbol, m.evidence["annotation_count"],
                  m.evidence["direct"] ? "direct" : "descendant")
    end
  end
end
