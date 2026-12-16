# Loads UniProt's positional features for the reviewed human proteome, which is
# what ACMG PM1 asks about (E5). ProteinFeatureCatalog does the work.
#
#   bundle exec rake protein_features:load
#   bundle exec rake protein_features:load FILE=uniprot_human.tsv RELEASE=2026_03   # offline
#   bundle exec rake protein_features:status
#
# One request, ~20,400 proteins, about 1 MB gzipped. Small enough to re-fetch
# rather than mirror — but "in a domain" is only reproducible against a stated
# UniProt release, which a fetch records from UniProt's own header (X4).
namespace :protein_features do
  desc "Load UniProt human protein features (DOMAIN, TRANSMEM, ACT_SITE, BINDING, MOTIF)"
  task load: :environment do
    lines, release =
      if ENV["FILE"].present?
        [ File.readlines(ENV["FILE"]), ENV["RELEASE"].presence ]
      else
        puts "fetching the reviewed human proteome from UniProt (one request)…"
        fetched = ProteinFeatureCatalog.fetch
        [ fetched.lines, fetched.release ]
      end
    abort "no rows returned" if lines.size < 2

    puts "release: #{release || 'not stated (pass RELEASE= with FILE=)'}"
    result = ProteinFeatureCatalog.load!(lines, release: release)
    puts "loaded #{result.features} features across #{result.proteins} reviewed human proteins"
    result.by_type.each { |type, count| puts format("  %-10s %6d", type, count) }
  end

  desc "What is loaded, and whether PM1 can be computed at all"
  task status: :environment do
    total = ProteinFeature.count
    if total.zero?
      puts "No protein features loaded — PM1 reports un-evaluated on every variant."
      puts "Run `rake protein_features:load`."
    else
      puts "#{total} features over #{ProteinFeature.distinct.count(:gene_symbol)} genes"
      ProteinFeature.group(:feature_type).count.sort.each { |t, c| puts format("  %-10s %6d", t, c) }
    end
  end
end
