# The ACMG suggester against ClinGen expert-panel classifications (X2), and VEP
# against ANNOVAR on the same transcripts (X3). docs/VARIANT_PIPELINE.md, §6
# Validation, has the whole sequence.
namespace :variants do
  namespace :benchmark do
    desc "Build the truth VCF from ClinGen's Evidence Repository export (FILE=erepo.tsv OUT=dir [FASTA=GRCh38.fa])"
    task truth: :environment do
      file = ENV.fetch("FILE") { abort "FILE=erepo.tsv is required (erepo.clinicalgenome.org/evrepo/api/classifications/all?format=tabbed)" }
      out = Pathname.new(ENV.fetch("OUT") { abort "OUT=directory is required" })
      fasta = ENV["FASTA"].presence || ENV["REFERENCE_FASTA_PATH"].presence || abort("FASTA= or REFERENCE_FASTA_PATH is required")
      FileUtils.mkdir_p(out)
      result = ClingenTruthSet.new(fasta).build(file, out.join("truth.vcf"), out.join("curations.jsonl"))
      File.write(out.join("truth.json"), JSON.pretty_generate(
        "source" => "ClinGen Evidence Repository", "file" => File.basename(file),
        "sha256" => Digest::SHA256.file(file).hexdigest, "built_at" => Time.current.utc.iso8601,
        "alleles" => result.records, "curations" => result.curations, "skipped" => result.skipped
      ))
      puts "#{result.records} alleles from #{result.curations} curations; skipped #{result.skipped.to_h}"
      puts "next: rake variants:ingest FILE=#{out.join('truth.vcf')} && rake variants:annotate RUN=latest " \
           "&& rake variants:annotate_local RUN=latest SCOPE=all && rake variants:benchmark:acmg RUN=latest TRUTH=#{out}"
    end

    desc "Score a truth-set run against the curations (RUN=id|latest TRUTH=dir [PUBLISH=1])"
    task acmg: :environment do
      run = ENV["RUN"].to_s == "latest" || ENV["RUN"].blank? ? AnalysisRun.order(id: :desc).first : AnalysisRun.find(ENV["RUN"])
      truth = Pathname.new(ENV.fetch("TRUTH") { abort "TRUTH=directory from variants:benchmark:truth is required" })
      concordance = AcmgConcordance.new(run, truth.join("curations.jsonl"))
      result = concordance.score
      summary = {
        "schema_version" => 1, "measurement" => "measured", "date" => Time.current.utc.iso8601,
        "truth_set" => JSON.parse(truth.join("truth.json").read),
        "pipeline" => { "analysis_run" => run.id, "pipeline_version" => run.pipeline_version,
                        "git_sha" => ENV["GIT_SHA"].presence || `git rev-parse HEAD 2>/dev/null`.strip.presence ||
                                     Rails.root.join("REVISION").then { |f| f.file? ? f.read.strip.presence : nil },
                        "catalogs" => CatalogSnapshot.for(run) },
        "result" => result
      }
      File.write(truth.join("summary.json"), JSON.pretty_generate(summary))
      CSV.open(truth.join("rows.csv"), "w") do |csv|
        csv << %w[caid panel truth suggested suggested_with_clinvar suggested_criteria panel_met]
        concordance.rows.each do |row|
          csv << [ row[:caid], row[:panel], row[:truth], row[:suggested], row[:suggested_with_clinvar],
                   row[:criteria].map { |c, s| "#{c}:#{s}" }.join(" "), row[:met].map { |c, s| "#{c}:#{s}" }.join(" ") ]
        end
      end
      klass = result["class"]
      puts "run #{run.id}: #{result['alleles_in_run']} of #{result['curated_alleles']} curated alleles; " \
           "class exact #{klass['exact']}, same side #{klass['same_side']}"
      result["criteria"].each do |code, c|
        puts format("  %-5s suggested %5d  panel %5d  precision %-6s recall %-6s", code, c["suggested"], c["panel_met"],
                    c["precision"].inspect, c["recall"].inspect)
      end
      if ENV["PUBLISH"] == "1"
        puts "published #{VariantValidationReport.publish!(summary)}"
      else
        puts "wrote #{truth.join('summary.json')}; PUBLISH=1 puts it on /validation"
      end
    end

    # Where solved cases' causal variants sit in their candidate lists: the top-1,
    # top-5 and top-10 measure the phenotype tools are compared on
    # (CandidateRankReport; docs/VARIANT_PIPELINE.md, "Phenotype ranking").
    desc "Rank of a known causal variant among a run's candidates " \
         "(RUN=id VARIANT=chr20:63413555:C:T, or CASES=cases.tsv with columns run, variant[, label])"
    task rank_report: :environment do
      cases = if ENV["CASES"].present?
        CSV.read(ENV["CASES"], col_sep: "\t", headers: true).map { |row| [ row["run"], row["variant"], row["label"] ] }
      else
        [ [ ENV.fetch("RUN") { abort "RUN=id VARIANT=chr:pos:ref:alt, or CASES=cases.tsv, is required" },
            ENV.fetch("VARIANT") { abort "VARIANT=chr:pos:ref:alt is required" }, nil ] ]
      end

      located = cases.filter_map do |run_id, variant, label|
        run = AnalysisRun.find_by(id: run_id) or next warn("  no run #{run_id.inspect}; skipped")
        CandidateRankReport.new(run).locate(variant, label: label)
      rescue CandidateRankReport::Error => e
        warn "  #{e.message}; skipped"
      end
      abort "no case could be located" if located.empty?

      puts format("%-28s %6s %11s %10s %10s %14s", "case", "run", "candidates", "exomiser", "evidence", "Exomiser gene")
      located.each do |item|
        position = ->(order) { item.positions.key?(order) ? (item.positions[order] || "missed") : "n/a" }
        puts format("%-28s %6d %11d %10s %10s %14s", item.label.to_s.truncate(28), item.run_id, item.candidates,
                    position.call(CandidateRanking::EXOMISER), position.call(CandidateRanking::EVIDENCE),
                    item.exomiser_rank || "—")
      end
      puts "── #{located.size} case(s): causal variant in the first k rows ──"
      CandidateRankReport.summary(located).each do |order, counts|
        shares = CandidateRankReport::TOP.map { |k| format("top-%d %d (%.1f%%)", k, counts[k], 100.0 * counts[k] / counts["cases"]) }
        puts format("  %-9s %s, not a candidate %d, of %d", order, shares.join(", "), counts["missed"], counts["cases"])
      end
    end
  end
end
