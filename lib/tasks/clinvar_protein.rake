# Builds the residue-keyed ClinVar index that PS1, PM5 and PM1's hot-spot half
# read (E4). ClinvarProteinIndex does the work.
#
#   bundle exec rake clinvar_protein:load                 # downloads ~442 MB
#   bundle exec rake clinvar_protein:load FILE=variant_summary.txt.gz [RELEASE=2026-10-20]
#   bundle exec rake clinvar_protein:status
#
# The source is `variant_summary.txt.gz` rather than the loaded `clinvar_variants`
# table, which carries no protein HGVS at all — see E4 in
# docs/VARIANT_PIPELINE_REMEDIATION.md.
namespace :clinvar_protein do
  desc "Load ClinVar missense variants keyed by residue (PS1, PM5, PM1 hot spot)"
  task load: :environment do
    source = ENV["FILE"].presence
    if source.nil?
      source = Rails.root.join("tmp", "variant_summary.txt.gz").to_s
      unless File.exist?(source)
        puts "downloading #{ClinvarProteinIndex::URL} (~442 MB)…"
        # -R keeps the server's Last-Modified as the file's time, which is the
        # only statement of which weekly release this is: variant_summary has no
        # header line that says.
        system("curl", "-sSL", "-R", "-o", source, ClinvarProteinIndex::URL, exception: true)
      end
    end
    abort "no such file: #{source}" unless File.exist?(source)

    release = ENV["RELEASE"].presence || "variant_summary dated #{File.mtime(source).utc.to_date.iso8601}"
    puts "release: #{release}"
    result = ClinvarProteinIndex.load!(source, release: release)
    puts "indexed #{result.stored} classified missense changes"
    result.by_classification.each { |c, n| puts format("  %-18s %8d", c, n) }
    # Said out loud, because the decision to drop them is the loader's and a
    # reader should not have to infer it from a row count.
    puts "  skipped #{result.skipped_uncertain} uncertain-significance rows (no rule reads them)"
    puts "  skipped #{result.skipped_unclassified} rows with no usable classification"
  end

  desc "What is indexed, and whether PS1/PM5 can be computed at all"
  task status: :environment do
    total = ClinvarProteinChange.count
    if total.zero?
      puts "No ClinVar protein changes indexed — PS1 and PM5 report un-evaluated on"
      puts "every variant. Run `rake clinvar_protein:load`."
    else
      puts "#{total} changes over #{ClinvarProteinChange.distinct.count(:gene_symbol)} genes"
      ClinvarProteinChange.group(:classification).count.sort.each { |c, n| puts format("  %-18s %8d", c, n) }
    end
  end
end
