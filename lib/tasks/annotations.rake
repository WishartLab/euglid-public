# Loading the reference knowledge that turns a filtered variant list into a
# shortlist worth reading.
#
# Everything else in this pipeline answers "what is this allele?" — its frequency,
# its predicted effect, its ClinVar record. These sources answer the question that
# comes after it: "is the gene it lands in one that causes disease, and which
# disease, inherited how, with what confidence, and does anyone consider it
# dose-sensitive?" A rare damaging missense in a gene nobody has ever linked to a
# phenotype is a different finding from the same variant in a definitive
# ClinGen-curated dominant gene, and without these tables the pipeline cannot tell
# them apart.
#
# The files are already on disk. This is the load.

# Helpers live in a module rather than as bare `def`s in the namespace, which
# would define them on Object. Constants are read inside task bodies, never at
# parse time: the rake file is loaded before eager loading, so touching an
# autoloaded constant here would raise NameError on every rails command.
module AnnotationsTaskSupport
  module_function

  def resolve_sources(spec)
    case spec.to_s.strip.downcase
    when "gene", "" then ReferenceKnowledgeLoader::GENE_SOURCES
    when "clinvar" then ReferenceKnowledgeLoader::CLINVAR_SOURCES
    when "all" then ReferenceKnowledgeLoader::ALL_SOURCES
    else
      named = spec.split(",").map(&:strip).reject(&:empty?)
      unknown = named - ReferenceKnowledgeLoader::ALL_SOURCES
      unless unknown.empty?
        abort "unknown source#{'s' if unknown.size > 1}: #{unknown.join(', ')}\n" \
              "known: #{ReferenceKnowledgeLoader::ALL_SOURCES.join(', ')}"
      end
      named
    end
  end

  # The loader's source name and the value in the row's `source` column differ
  # for the ClinVar sidecars (the file is plural, one row is singular) and for
  # OMIM (the file is genemap2, the rows are OMIM's).
  def evidence_source_key(name)
    { "clinvar_citations" => "clinvar_citation",
      "clinvar_submissions" => "clinvar_submission",
      "omim_genemap" => "omim" }.fetch(name, name)
  end
end

namespace :annotations do
  desc "Load gene/disease reference knowledge into PostgreSQL (SOURCES=gene|clinvar|all|a,b,c)"
  task load_knowledge: :environment do
    names = AnnotationsTaskSupport.resolve_sources(ENV.fetch("SOURCES", "gene"))
    loader = ReferenceKnowledgeLoader.new

    # Every path checked before the first row is written. These loads run for
    # tens of minutes; discovering a missing download partway through would
    # discard the sources that had already succeeded.
    missing = names.filter_map do |name|
      path = loader.sources.fetch(name)
      "#{name}: #{path}" unless File.file?(path)
    end
    abort "missing reference files:\n  #{missing.join("\n  ")}" if missing.any?

    puts "── loading #{names.size} reference source#{'s' unless names.size == 1} ──"
    total = 0
    started = Time.current

    results = loader.load!(names) do |name, phase, detail|
      if phase == :start
        print "  #{name.ljust(24)} "
        $stdout.flush
      else
        total += detail[:rows]
        puts format("%9d rows  %7.1fs", detail[:rows], detail[:seconds])
      end
    end

    puts "── #{total} rows in #{(Time.current - started).round(1)}s ──"
    results.each { |name, rows| puts "  WARNING: #{name} loaded 0 rows" if rows.zero? }
    Rake::Task["annotations:knowledge_status"].invoke
  end

  desc "Fetch ClinGen's released gene-specific ACMG/AMP specifications (CSpec) for SOURCES=clingen_cspec"
  task fetch_cspec: :environment do
    root = File.dirname(ReferenceKnowledgeSources.current.fetch("clingen_cspec"))
    path = ClingenSpecificationFetcher.new(root: root).fetch!
    snapshot = JSON.parse(File.read(path))
    records = snapshot["documents"].flat_map { |document| ClingenSpecification.compile(document) }
    read = records.sum { |r| r["frequency"].values.flatten.count { |f| !f["unread"] } }
    unread = records.sum { |r| r["frequency"].values.flatten.count { |f| f["unread"] } }
    puts "#{snapshot['specifications']} released specifications, #{records.map { |r| r['gene'] }.uniq.size} genes, " \
         "#{read} frequency cut-offs read and #{unread} left to EUGLID's defaults"
    puts "wrote #{path}; next: rake annotations:load_knowledge SOURCES=clingen_cspec, then " \
         "rake variants:annotate_local RUN=<id> STAGES=acmg to re-assess a run"
  end

  desc "Download OMIM's files with the lab's academic key (OMIM_DOWNLOAD_KEY) and point omim/current at them"
  task fetch_omim: :environment do
    root = File.dirname(File.dirname(ReferenceKnowledgeSources.current.fetch("omim_genemap")))
    dated = OmimFetcher.new(root: root).fetch!
    phenotypes = OmimGenemap.phenotypes_in(dated.join("genemap2.txt"))
    puts "wrote #{dated} (#{phenotypes} gene-phenotype entries); omim/current -> #{dated.basename}"
    puts "next: rake annotations:load_knowledge SOURCES=omim_genemap, then " \
         "rake variants:annotate_local RUN=<id> STAGES=gene_evidence,acmg to bring a run up to it"
  end

  desc "Report which reference knowledge sources are loaded and how many rows each holds"
  task knowledge_status: :environment do
    counts = ReferenceEvidenceRecord.group(:source).count
    terms = ReferenceTerm.group(:ontology).count

    puts "── reference_terms ──"
    if terms.empty?
      puts "  (empty)"
    else
      terms.sort.each { |ontology, count| puts format("  %-24s %9d", ontology, count) }
    end

    puts "── reference_evidence_records ──"
    known = ReferenceKnowledgeLoader::ALL_SOURCES.map { |n| AnnotationsTaskSupport.evidence_source_key(n) }
    (known - %w[hpo_terms mondo]).each do |key|
      count = counts.fetch(key, 0)
      puts format("  %-24s %9d%s", key, count, count.zero? ? "   NOT LOADED" : "")
    end
    (counts.keys - known).sort.each do |key|
      puts format("  %-24s %9d   (unrecognised)", key, counts[key])
    end
  end

  # A committed slice of the real reference tables, for the E2E.
  #
  # Same idea as spec/fixtures/annotation_seam: the integration test should run
  # against data the sources actually contain, not against invented rows that
  # happen to satisfy the code. Handwritten fixtures agree with whatever the
  # author believed the schema was; a slice of the loaded tables disagrees loudly
  # when a source changes shape.
  #
  # Bounded on purpose. HPO alone carries 349 phenotype rows for HSPG2, so
  # per-gene and per-disease caps keep the file small enough to read in a diff
  # while still covering every source the annotator joins.
  desc "Re-record spec/fixtures/reference_knowledge from the loaded tables (GENES=A,B)"
  task refresh_knowledge_fixture: :environment do
    genes = ENV.fetch("GENES", "ATP13A2,PLEKHG5,HSPG2,CLCNKA,PPARGC1B").split(",").map { _1.strip.upcase }
    per_gene = Integer(ENV.fetch("PER_GENE", 20))

    evidence = genes.flat_map do |gene|
      ReferenceKnowledgeLoader::GENE_SOURCES.flat_map do |source|
        next [] if %w[hpo_terms mondo hpo_disease_phenotype].include?(source)
        scope = ReferenceEvidenceRecord.where(source: source, gene_symbol: gene).order(:id)
        # Constraint keeps MANE and canonical plus a couple of others, so the
        # E2E exercises transcript selection rather than assuming one row.
        rows = if source == "gnomad_constraint"
                 all = scope.to_a
                 (all.select { |r| r.payload["mane_select"].to_s == "true" }.first(1) +
                  all.select { |r| r.payload["canonical"].to_s == "true" }.first(1) +
                  all.reject { |r| r.payload["canonical"].to_s == "true" }.first(2)).uniq(&:record_key)
        else
                 scope.limit(per_gene).to_a
        end
        rows
      end
    end

    # Held to a tighter cap than the gene sources: this is the widest join in the
    # annotator (272 rows across five genes at the gene cap) and the payload it
    # carries is the largest, while the assertion only needs the link to exist.
    disease_ids = evidence.filter_map(&:disease_id).uniq
    evidence += disease_ids.flat_map do |disease_id|
      ReferenceEvidenceRecord.where(source: "hpo_disease_phenotype", disease_id: disease_id)
                             .order(:id).limit(Integer(ENV.fetch("PER_DISEASE", 4))).to_a
    end

    # A source with no rows for these particular genes is still a source the
    # annotator's preflight requires, and a fixture that omits it represents a
    # half-loaded install rather than a working one. gnomAD's LoF curation covers
    # only 734 variants genome-wide, so it usually falls in this case.
    ReferenceKnowledgeLoader::GENE_SOURCES.each do |source|
      next if %w[hpo_terms mondo].include?(source)
      next if evidence.any? { |record| record.source == source }
      evidence += ReferenceEvidenceRecord.where(source: source).order(:id).limit(2).to_a
    end

    phenotype_ids = evidence.filter_map(&:phenotype_id).uniq
    terms = ReferenceTerm.where(ontology: "HP", term_id: phenotype_ids).to_a +
            ReferenceTerm.where(ontology: "MONDO", term_id: disease_ids).to_a +
            ReferenceTerm.where(ontology: "MONDO")
                         .where("xrefs && ARRAY[?]::varchar[]", disease_ids).limit(50).to_a

    payload = {
      "generated_at" => Time.current.utc.iso8601,
      "genes" => genes,
      "evidence" => evidence.uniq { |r| [ r.source, r.record_key ] }.map do |record|
        record.slice(:source, :record_key, :gene_symbol, :gene_id, :disease_id,
                     :phenotype_id, :classification, :inheritance, :payload)
      end,
      "terms" => terms.uniq(&:id).map { |term| term.slice(:ontology, :term_id, :name, :synonyms, :xrefs) }
    }

    path = Rails.root.join("spec/fixtures/reference_knowledge/gene_evidence.json")
    FileUtils.mkdir_p(path.dirname)
    path.write("#{JSON.pretty_generate(payload)}\n")
    puts "wrote #{path.relative_path_from(Rails.root)}: " \
         "#{payload['evidence'].size} evidence rows, #{payload['terms'].size} terms, " \
         "#{(path.size / 1024.0).round(1)} KB"
  end

  # GeneEvidenceRunAnnotator refuses to run without these; checking here means a
  # long annotation does not fail an hour in on something knowable up front.
  desc "Verify the reference knowledge GeneEvidenceRunAnnotator requires is present"
  task verify_knowledge: :environment do
    loaded = ReferenceEvidenceRecord.distinct.pluck(:source)
    missing = GeneEvidenceRunAnnotator::REQUIRED_SOURCES - loaded
    missing << "MONDO terms" unless ReferenceTerm.where(ontology: "MONDO").exists?
    missing << "HPO terms" unless ReferenceTerm.where(ontology: "HP").exists?

    if missing.empty?
      puts "gene evidence ready: #{loaded.size} sources, " \
           "#{ReferenceEvidenceRecord.count} evidence rows, #{ReferenceTerm.count} terms"
    else
      abort "not ready — missing #{missing.join(', ')}\n" \
            "run: bundle exec rake annotations:load_knowledge"
    end
  end
end
