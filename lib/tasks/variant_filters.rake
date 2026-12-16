# Seed the default filter cascade and run it (or any cascade) over a run.
#
#   bundle exec rake variant_filters:seed                 # upsert the shipped default passes
#   bundle exec rake variants:run_passes RUN=latest       # run the default cascade on a run
#   bundle exec rake variants:run_passes RUN=9
#
# RUN accepts a numeric analysis_run id or "latest" (most recent run).
namespace :variant_filters do
  desc "Seed/refresh a filter cascade (TEMPLATE=rare_disease|newgs_snv|giab_benchmark|cnv|all)"
  task seed: :environment do
    wanted = ENV["TEMPLATE"].to_s
    names = wanted == "all" ? FilterTemplates.names : [ wanted.presence || FilterTemplates::DEFAULT ]

    names.each do |name|
      sets = FilterTemplates.fetch(name).upsert!
      puts "#{name}: seeded #{sets.size} filter set(s)"
      sets.each { |s| puts "  #{s[:filter_set].name} v#{s[:filter_set].version}  (#{s[:label]})" }
    end
  rescue FilterTemplates::UnknownTemplate => e
    abort e.message
  end

  desc "List the shipped cascade templates"
  task templates: :environment do
    FilterTemplates.names.each do |name|
      passes = FilterTemplates.fetch(name).passes
      puts format("  %-16s %d passes  %s", name, passes.size,
                  passes.map { |p| p[:label] }.join(" -> "))
    end
  end
end

namespace :variants do
  # Separate from run_passes because it is a derivation, not a filter: it writes
  # comp_het_group/comp_het_status onto run_variants, and the cascade then reads
  # them like any other column. Re-runnable — the deriver clears its previous
  # labels first.
  desc "Derive compound heterozygosity (RUN=id|latest [MAX_AF=0.01])"
  task compound_het: :environment do
    run =
      if ENV["RUN"].to_s == "latest" || ENV["RUN"].blank?
        AnalysisRun.order(id: :desc).first
      else
        AnalysisRun.find(ENV["RUN"])
      end
    abort "no analysis run found" unless run

    max_af = (ENV["MAX_AF"] || CompoundHetDeriver::DEFAULT_MAX_AF).to_f
    # PARTNERS=any restores symbol-only pairing for a run whose consequence
    # annotation you distrust, or to reproduce a derivation made before the
    # restriction existed.
    restrict = ENV["PARTNERS"].to_s == "any" ? false : nil
    deriver = CompoundHetDeriver.new(run, max_af: max_af, restrict_partners: restrict)
    started = Time.current
    tally = deriver.derive!
    elapsed = (Time.current - started).round(1)

    puts "── compound het for run ##{run.id} (AF ceiling #{max_af}) ─────────"
    if deriver.restricted?
      puts "  partners: #{CompoundHetDeriver::PARTNER_CONSEQUENCES.join(', ')} (or a CNV)"
    else
      # Not a footnote. Without it the numbers below mean something different from
      # what they mean on every other run, and nothing else on screen says so.
      puts "  partners: ANY variant sharing a gene symbol — no consequence " \
           "annotation on this run, so \"in the gene\" could not be checked"
    end
    if tally.empty?
      puts "  no gene carries two rare proband hets"
    else
      RunVariant::COMP_HET_STATUSES.each do |status|
        next unless tally[status]

        puts format("  %-16s %5d variants in %d gene(s)", status, tally[status],
                    run.run_variants.where(comp_het_status: status)
                       .distinct.count(:comp_het_group))
      end
      trans = tally.values_at(*RunVariant::COMP_HET_TRANS).compact.sum
      puts "  #{trans} of #{tally.values.sum} are provably on opposite copies"
    end
    puts "  #{elapsed}s"
  end

  # The submission form collects these; this is for a run that already exists —
  # a rake ingest, a re-analysis after the clinician sent the terms, or the
  # reference trio nobody typed a phenotype for.
  desc "Record the proband's HPO terms on a run (RUN=id|latest TERMS=HP:0001250,HP:0011097)"
  task phenotype: :environment do
    run =
      if ENV["RUN"].to_s == "latest" || ENV["RUN"].blank?
        AnalysisRun.order(id: :desc).first
      else
        AnalysisRun.find(ENV["RUN"])
      end
    abort "no analysis run found" unless run

    terms = ENV["TERMS"].to_s.split(/[,\s]+/).map { |t| t.strip.upcase }.reject(&:empty?).uniq
    if terms.empty?
      puts "── phenotype for run ##{run.id} ─────────"
      if run.phenotype_terms.empty?
        puts "  none recorded. Pass TERMS=HP:0001250,... to set them."
      else
        names = ReferenceTerm.where(ontology: PhenotypeMatch::ONTOLOGY,
                                    term_id: run.phenotype_terms).pluck(:term_id, :name).to_h
        run.phenotype_terms.each { |t| puts format("  %-12s %s", t, names[t] || "(name not loaded)") }
      end
      next
    end

    known = ReferenceTerm.where(ontology: PhenotypeMatch::ONTOLOGY, term_id: terms).pluck(:term_id)
    abort "no HPO ontology loaded — run `rake annotations:load_knowledge SOURCES=hpo_terms`" if
      known.empty? && !ReferenceTerm.where(ontology: PhenotypeMatch::ONTOLOGY).exists?
    unknown = terms - known
    abort "unknown HPO term(s): #{unknown.join(', ')}" if unknown.any?

    run.update!(phenotype_terms: terms)
    # The proband is affected by the act of having a phenotype recorded. Said out
    # loud because it writes a column nothing else writes.
    proband = run.samples.find_by(pedigree_role: Sample::PROBAND)
    proband&.update!(affected: true)

    puts "run ##{run.id}: recorded #{terms.size} HPO term(s)"
    puts "  #{proband.name} marked affected" if proband
    puts "  re-run `rake variants:annotate_local RUN=#{run.id}` to apply them — PP4 and " \
         "ClinGen section 5 read the per-allele match, not the terms themselves."
  end

  desc "Run a filter cascade over a run (RUN=id|latest [TEMPLATE=rare_disease])"
  task run_passes: :environment do
    run =
      if ENV["RUN"].to_s == "latest" || ENV["RUN"].blank?
        AnalysisRun.order(id: :desc).first
      else
        AnalysisRun.find(ENV["RUN"])
      end
    abort "no analysis run found" unless run

    template = ENV["TEMPLATE"].presence || FilterTemplates::DEFAULT
    begin
      passes = FilterTemplates.fetch(template).upsert!
    rescue FilterTemplates::UnknownTemplate => e
      abort e.message
    end
    # Named, so re-running one cascade from the CLI releases only its own claims
    # and leaves the other cascade's badges standing.
    rows = PassRunner.new(run).run!(passes, template: template)

    puts "── #{template} passes for run ##{run.id} (#{run.study_design}) ──────────"
    rows.each do |ap|
      if ap.variant_count
        puts format("  pass %d  %-22s matched=%-7d new=%-7d", ap.ordinal, ap.label, ap.variant_count, ap.new_variant_count)
      else
        puts format("  pass %d  %-22s NOT EVALUATED — run lacks: %s", ap.ordinal, ap.label, ap.unavailable_fields.join(", "))
      end
    end
    surfaced = run.run_variants.surfaced.count
    puts "  surfaced #{surfaced} / #{run.run_variants.count} variants across the cascade"
    if rows.all? { |r| r.variant_count.nil? }
      missing = rows.flat_map(&:unavailable_fields).uniq.sort
      puts "  (no pass could be evaluated — this run carries none of: #{missing.join(', ')})"
      if template == "newgs_snv"
        puts "   newgs_snv reproduces published methods verbatim. VQSLOD needs a GATK-called"
        puts "   VCF; the *_priority fields need a TCAG annotated table. Reporting that is"
        puts "   the correct outcome, not a failure — use rare_disease for a generic VCF."
      end
    end
  end
end
