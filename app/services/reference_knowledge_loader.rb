require "csv"
require "digest"
require "zlib"

# Loads join-heavy ontology, gene/disease, and ClinVar evidence sources into
# relational reference tables. Bulk variant/interval catalogs deliberately stay
# on disk.
class ReferenceKnowledgeLoader
  BATCH_SIZE = 2_000

  # The gene- and disease-level knowledge GeneEvidenceRunAnnotator needs. Roughly
  # 330 MB of text on disk; a few million rows and some tens of minutes to load.
  GENE_SOURCES = %w[
    hpo_terms mondo hpo_gene_phenotype hpo_gene_disease hpo_disease_phenotype
    gencc clingen_validity clingen_dosage g2p cgd
    gnomad_constraint gnomad_lof_curation
  ].freeze

  # ClinVar's relational sidecars, which ClinvarEvidenceRunAnnotator reads. Held
  # apart from the gene sources because they are a different order of magnitude:
  # 6.4 M submissions and 4.6 M citations against a few million gene-level rows.
  # Loading them is an opt-in, not part of standing up gene evidence.
  CLINVAR_SOURCES = %w[clinvar_citations clinvar_submissions].freeze

  # ClinGen expert panels' gene-specific ACMG/AMP rules, which AcmgEvidence reads
  # (ClingenSpecification). Fetched with `rake annotations:fetch_cspec`; apart
  # from the gene sources so a host that has not fetched it can still load them.
  SPECIFICATION_SOURCES = %w[clingen_cspec].freeze

  # OMIM's gene-phenotype map. Apart from the gene sources because it is licensed:
  # it is downloaded with an academic key (`rake annotations:fetch_omim`), and a
  # host without one must still be able to load everything else.
  OMIM_SOURCES = %w[omim_genemap].freeze

  ALL_SOURCES = (GENE_SOURCES + CLINVAR_SOURCES + SPECIFICATION_SOURCES + OMIM_SOURCES).freeze

  # Which method loads which source, so a caller can name a subset and so an
  # unknown name fails loudly rather than silently loading nothing.
  LOADERS = {
    "hpo_terms" => ->(loader) { loader.load_ontology!("HP", loader.sources.fetch("hpo_terms")) },
    "mondo" => ->(loader) { loader.load_ontology!("MONDO", loader.sources.fetch("mondo")) },
    "hpo_gene_phenotype" => ->(loader) { loader.load_hpo_gene_phenotype! },
    "hpo_gene_disease" => ->(loader) { loader.load_hpo_gene_disease! },
    "hpo_disease_phenotype" => ->(loader) { loader.load_hpo_disease_phenotype! },
    "gencc" => ->(loader) { loader.load_gencc! },
    "clingen_validity" => ->(loader) { loader.load_clingen_validity! },
    "clingen_dosage" => ->(loader) { loader.load_clingen_dosage! },
    "g2p" => ->(loader) { loader.load_g2p! },
    "cgd" => ->(loader) { loader.load_cgd! },
    "gnomad_constraint" => ->(loader) { loader.load_gnomad_constraint! },
    "gnomad_lof_curation" => ->(loader) { loader.load_gnomad_lof_curation! },
    "clinvar_citations" => ->(loader) { loader.load_clinvar_citations! },
    "clinvar_submissions" => ->(loader) { loader.load_clinvar_submissions! },
    "clingen_cspec" => ->(loader) { loader.load_clingen_cspec! },
    "omim_genemap" => ->(loader) { loader.load_omim_genemap! }
  }.freeze

  attr_reader :sources

  def initialize(sources: ReferenceKnowledgeSources.current)
    @sources = sources
  end

  def load_all! = load!(ALL_SOURCES)

  def load_gene_knowledge! = load!(GENE_SOURCES)

  # Loads the named sources in the given order and returns {name => rows}.
  #
  # Each source is replaced wholesale inside its own transaction, so an
  # interrupted load leaves the sources that finished intact and the one that
  # failed untouched — a re-run resumes rather than restarts.
  def load!(names, &progress)
    Array(names).map(&:to_s).to_h do |name|
      loader = LOADERS.fetch(name) do
        raise ReferenceKnowledgeSources::MissingSource,
              "unknown reference source #{name.inspect}; known: #{ALL_SOURCES.join(', ')}"
      end
      progress&.call(name, :start, nil)
      started = Process.clock_gettime(Process::CLOCK_MONOTONIC)
      path = sources.require_file!(sources.fetch(name))
      checksum = Digest::SHA256.file(path).hexdigest
      rows = ReferenceDataRelease.transaction do
        count = loader.call(self)
        ReferenceDataRelease.find_or_initialize_by(source: name).update!(
          version: source_version(path), sha256: checksum,
          record_count: count, imported_at: Time.current
        )
        count
      end
      progress&.call(name, :done, { rows: rows, seconds: Process.clock_gettime(Process::CLOCK_MONOTONIC) - started })
      [ name, rows ]
    end
  end

  def load_ontology!(ontology, path)
    sources.require_file!(path)
    rows = []
    written = 0
    ReferenceTerm.transaction do
      ReferenceTerm.where(ontology: ontology).delete_all
      each_obo_term(path) do |term|
        next unless term["id"]&.start_with?("#{ontology}:")
        rows << {
          ontology: ontology, term_id: term["id"], name: term["name"], definition: term["def"],
          synonyms: Array(term["synonym"]), xrefs: normalized_xrefs(term["xref"]),
          payload: term.except("id", "name", "def", "synonym", "xref")
                       .merge("xref_assertions" => Array(term["xref"])),
          created_at: Time.current, updated_at: Time.current
        }
        written += flush_terms(rows)
      end
      written += flush_terms(rows, force: true)
    end
    written
  end

  def load_hpo_gene_phenotype!
    path = sources.fetch("hpo_gene_phenotype")
    replace_evidence("hpo_gene_phenotype") do |emit|
      each_table(path) do |row|
        emit.call(
          gene_symbol: row["gene_symbol"], gene_id: row["ncbi_gene_id"],
          phenotype_id: row["hpo_id"], disease_id: row["disease_id"],
          payload: row, key: [ row["ncbi_gene_id"], row["hpo_id"], row["disease_id"] ]
        )
      end
    end
  end

  def load_hpo_gene_disease!
    path = sources.fetch("hpo_gene_disease")
    replace_evidence("hpo_gene_disease") do |emit|
      each_table(path) do |row|
        emit.call(
          gene_symbol: row["gene_symbol"], gene_id: row["ncbi_gene_id"],
          disease_id: row["disease_id"], classification: row["association_type"],
          payload: row, key: [ row["ncbi_gene_id"], row["disease_id"], row["source"] ]
        )
      end
    end
  end

  def load_hpo_disease_phenotype!
    path = sources.fetch("hpo_disease_phenotype")
    replace_evidence("hpo_disease_phenotype") do |emit|
      each_table(path, comments: true) do |row|
        emit.call(
          disease_id: row["database_id"], phenotype_id: row["hpo_id"],
          classification: row["evidence"], payload: row,
          key: [ row["database_id"], row["hpo_id"], row["reference"], row["biocuration"] ]
        )
      end
    end
  end

  # GenCC is the one tab-separated source that is genuinely CSV-quoted: a handful
  # of its disease titles contain a literal tab inside a quoted field, and a few
  # records span more than one physical line. Splitting on tab would silently
  # shred those rows into fragments of the wrong width, so this one gets a real
  # CSV parse with a tab separator.
  def load_gencc!
    path = sources.fetch("gencc")
    sources.require_file!(path)
    replace_evidence("gencc") do |emit|
      CSV.foreach(path, col_sep: "\t", headers: true, liberal_parsing: true) do |csv_row|
        row = csv_row.to_h
        emit.call(
          gene_symbol: row["gene_symbol"], gene_id: row["gene_curie"],
          disease_id: row["disease_curie"], classification: row["classification_title"],
          inheritance: row["moi_title"], payload: row, key: [ row["sgc_id"], row["version_number"] ]
        )
      end
    end
  end

  def load_clingen_validity!
    path = sources.fetch("clingen_validity")
    replace_evidence("clingen_validity") do |emit|
      each_csv_after_header(path, "GENE SYMBOL") do |row|
        emit.call(
          gene_symbol: row["GENE SYMBOL"], gene_id: row["GENE ID (HGNC)"],
          disease_id: row["DISEASE ID (MONDO)"], classification: row["CLASSIFICATION"],
          inheritance: row["MOI"], payload: row,
          key: [ row["GENE ID (HGNC)"], row["DISEASE ID (MONDO)"], row["MOI"] ]
        )
      end
    end
  end

  def load_clingen_dosage!
    path = sources.fetch("clingen_dosage")
    replace_evidence("clingen_dosage") do |emit|
      each_csv_after_header(path, "GENE/REGION") do |row|
        next unless row["HGNC/ISCA"].to_s.start_with?("HGNC:")
        emit.call(
          gene_symbol: row["GENE/REGION"], gene_id: row["HGNC/ISCA"],
          classification: [ row["HAPLOINSUFFICIENCY"], row["TRIPLOSENSITIVITY"] ].compact.join(" / "),
          payload: row, key: row["HGNC/ISCA"]
        )
      end
    end
  end

  def load_g2p!
    path = sources.fetch("g2p")
    replace_evidence("g2p") do |emit|
      CSV.foreach(path, headers: true) do |csv_row|
        row = csv_row.to_h
        emit.call(
          gene_symbol: row["gene symbol"], gene_id: prefixed("HGNC", row["hgnc id"]),
          disease_id: row["disease MONDO"].presence || prefixed("OMIM", row["disease mim"]),
          phenotype_id: nil, classification: row["confidence"], inheritance: row["allelic requirement"],
          payload: row, key: row["g2p id"]
        )
      end
    end
  end

  def load_cgd!
    path = sources.fetch("cgd")
    replace_evidence("cgd") do |emit|
      each_table(path) do |row|
        emit.call(
          gene_symbol: row["GENE"], gene_id: prefixed("HGNC", row["HGNC ID"]),
          classification: row["CONDITION"], inheritance: row["INHERITANCE"], payload: row,
          key: [ row["GENE"], row["CONDITION"], row["INHERITANCE"] ]
        )
      end
    end
  end

  # One row per specification and gene, the compiled rules as the payload
  # (ClingenSpecification.compile). Only released specifications: one in pilot
  # or awaiting approval is a draft its panel has not stood behind.
  def load_clingen_cspec!
    path = sources.fetch("clingen_cspec")
    documents = JSON.parse(File.read(path)).fetch("documents")
    replace_evidence(ClingenSpecification::SOURCE) do |emit|
      documents.flat_map { |document| ClingenSpecification.compile(document) }.each do |record|
        next unless record["status"] == ClingenSpecification::RELEASED

        emit.call(
          gene_symbol: record["gene"], disease_id: record["diseases"].first,
          classification: record["label"].presence, inheritance: record["inheritance"].join("; ").presence,
          payload: record, key: [ record["id"], record["gene"] ]
        )
      end
    end
  end

  # One record per gene and phenotype (OmimGenemap). Rows with no HGNC symbol
  # are skipped: they are loci placed by linkage or cytogenetics with no gene
  # named, and a variant's gene could never match them.
  #
  # Only a confirmed relationship sets `inheritance`, which is the column
  # AcmgEvidence#gene_modes reads across every source. A provisional,
  # susceptibility or non-disease entry keeps its inheritance in the payload,
  # where a reviewer sees it, but does not decide a gene's mode. A non-disease
  # entry carries no `disease_id`, so it does not join the disease union either.
  def load_omim_genemap!
    path = sources.fetch("omim_genemap")
    replace_evidence(OmimGenemap::SOURCE) do |emit|
      checked = false
      each_table(path, comments: true) do |row|
        unless checked
          missing = OmimGenemap::COLUMNS.values - row.keys
          raise ReferenceKnowledgeSources::MissingSource, "#{path} has no #{missing.join(', ')} column" if missing.any?
          checked = true
        end
        mim = row[OmimGenemap::COLUMNS[:mim]].to_s.strip
        symbol = row[OmimGenemap::COLUMNS[:symbol]].to_s.strip
        next unless mim.match?(/\A\d{6}\z/) && symbol.present?

        OmimGenemap.phenotypes(row[OmimGenemap::COLUMNS[:phenotypes]], mim).each do |phenotype|
          emit.call(
            gene_symbol: symbol, gene_id: prefixed("NCBIGene", row[OmimGenemap::COLUMNS[:entrez]].to_s.strip),
            disease_id: (phenotype.disease_id unless phenotype.non_disease),
            classification: phenotype.status,
            inheritance: (phenotype.inheritance.join("; ").presence if phenotype.confirmed?),
            payload: {
              "gene_mim" => mim, "phenotype_mim" => phenotype.mim, "phenotype" => phenotype.name,
              "mapping_key" => phenotype.mapping_key, "inheritance" => phenotype.inheritance,
              "provisional" => phenotype.provisional, "susceptibility" => phenotype.susceptibility,
              "non_disease" => phenotype.non_disease,
              "cyto" => row[OmimGenemap::COLUMNS[:cyto]].to_s.strip.presence
            }.compact,
            key: [ mim, phenotype.mim, phenotype.name ]
          )
        end
      end
    end
  end

  def load_gnomad_constraint!
    path = sources.fetch("gnomad_constraint")
    selected = %w[gene gene_id transcript canonical mane_select chromosome start_position end_position gene_flags constraint_flags mis.oe mis.z_score lof.oe lof.z_score lof.oe_ci.upper lof.pLI lof.pNull lof.pRec]
    replace_evidence("gnomad_constraint") do |emit|
      each_table(path) do |row|
        payload = row.slice(*selected)
        emit.call(
          gene_symbol: row["gene"], gene_id: row["gene_id"], payload: payload,
          classification: row["canonical"].to_s == "true" ? "canonical" : nil,
          key: [ row["gene_id"], row["transcript"] ]
        )
      end
    end
  end

  def load_gnomad_lof_curation!
    path = sources.fetch("gnomad_lof_curation")
    replace_evidence("gnomad_lof_curation") do |emit|
      CSV.foreach(path, headers: true) do |csv_row|
        row = csv_row.to_h
        gene_id, gene = row["Gene"].to_s.split(":", 2)
        emit.call(
          gene_symbol: gene, gene_id: gene_id, classification: row["Verdict"], payload: row,
          key: row["Variant ID"]
        )
      end
    end
  end

  # 4.6 M rows. Only the source/id pair is ever read — the rest of each row is
  # either already a column here or never looked at — so the payload is trimmed to
  # those two. Storing the whole row would roughly triple the table for fields
  # nothing queries.
  def load_clinvar_citations!
    path = sources.fetch("clinvar_citations")
    replace_evidence("clinvar_citation") do |emit|
      each_table(path) do |row|
        emit.call(
          variation_id: row["VariationID"],
          payload: { "source" => row["citation_source"], "id" => row["citation_id"] }.compact_blank,
          key: [ row["VariationID"], row["citation_source"], row["citation_id"], row["organization_ids"] ]
        )
      end
    end
  end

  # 6.4 M rows, 16 columns. Kept: what decides how much an aggregate ClinVar label
  # is worth — who said it, under what review status, by what method, against which
  # condition, and whether it counts toward the aggregate at all. Dropped: the free
  # text (Description, ExplanationOfInterpretation), the submitted-phenotype string
  # that duplicates the reported one, and the somatic/oncogenic columns a germline
  # pipeline never reads. Those are the long fields; keeping them would cost several
  # GB to store text no query touches.
  SUBMISSION_FIELDS = {
    "ReviewStatus" => "review_status",
    "CollectionMethod" => "method",
    "Submitter" => "submitter",
    "ReportedPhenotypeInfo" => "condition",
    "ContributesToAggregateClassification" => "contributes"
  }.freeze

  def load_clinvar_submissions!
    path = sources.fetch("clinvar_submissions")
    replace_evidence("clinvar_submission") do |emit|
      each_table(path, comments: true) do |row|
        payload = SUBMISSION_FIELDS.each_with_object({}) do |(column, key), out|
          value = row[column].to_s.strip
          out[key] = value unless value.empty? || value == "-"
        end
        # Normalised here rather than at read time so the annotator can take a
        # plain lexical max() over ISO dates. "May 15, 2017" does not sort.
        last_evaluated = parse_clinvar_date(row["DateLastEvaluated"])
        payload["last_evaluated"] = last_evaluated if last_evaluated

        emit.call(
          variation_id: row["VariationID"], gene_symbol: row["SubmittedGeneSymbol"],
          classification: row["ClinicalSignificance"], payload: payload,
          key: [ row["VariationID"], row["SCV"] ]
        )
      end
    end
  end

  def parse_clinvar_date(value)
    value = value.to_s.strip
    return nil if value.empty? || value == "-"
    Date.strptime(value, "%b %d, %Y").iso8601
  rescue Date::Error
    nil
  end

  private

  # Read only an explicit upstream statement. A download/import date is not a
  # source release. Most tabular sources do not declare one, so return nil.
  #
  # Three statements count besides an ontology's `data-version:` or HPO's
  # `#version:`: ClinGen's CSVs open with a quoted `FILE CREATED: 2026-08-05` row,
  # OMIM's files with `# Generated: 2026-12-14`, and gnomAD publishes each release
  # under its own `v4.1.1/` directory, which the path keeps.
  def source_version(path)
    value = nil
    reader = lambda do |io|
      20.times do
        line = io.gets
        break unless line
        match = line.match(/\A(?:data-version:|#version:)\s*(.+)/) ||
                line.match(/\A"?FILE CREATED:\s*([^",]+)/i) ||
                line.match(/\A#\s*Generated:\s*(\d{4}-\d{2}-\d{2})/) ||
                line.match(/\A\s*"version":\s*"([^"]+)"/)
        value ||= match[1].strip if match
      end
    end
    if path.end_with?(".gz", ".bgz")
      Zlib::GzipReader.open(path, &reader)
    else
      File.open(path, "r", &reader)
    end
    value || path.to_s[%r{/v(\d+(?:\.\d+)+)/}, 1]&.then { |release| "v#{release}" }
  end

  def replace_evidence(source)
    path_source = source
    batch = []
    written = 0
    ReferenceEvidenceRecord.transaction do
      ReferenceEvidenceRecord.where(source: source).delete_all
      emit = lambda do |attributes|
        raw_key = Array(attributes.delete(:key)).join("\u001f")
        attributes[:gene_symbol] = attributes[:gene_symbol].to_s.strip.upcase.presence
        batch << attributes.merge(
          source: path_source, record_key: Digest::SHA256.hexdigest(raw_key),
          created_at: Time.current, updated_at: Time.current
        )
        written += flush_evidence(batch)
      end
      yield emit
      written += flush_evidence(batch, force: true)
    end
    written
  end

  # Returns rows actually inserted, which is not the same as rows offered: the
  # unique index makes a repeated record_key a no-op, and several of these files
  # legitimately repeat one (HPO lists the same gene/phenotype pair under two
  # diseases). Reporting the offered count would overstate every load.
  def flush_evidence(batch, force: false)
    return 0 if batch.empty? || (!force && batch.size < BATCH_SIZE)
    written = ReferenceEvidenceRecord.insert_all(
      batch, unique_by: "idx_reference_evidence_source_key"
    ).rows.size
    batch.clear
    written
  end

  def flush_terms(batch, force: false)
    return 0 if batch.empty? || (!force && batch.size < BATCH_SIZE)
    written = ReferenceTerm.insert_all(batch, unique_by: %i[ontology term_id]).rows.size
    batch.clear
    written
  end

  def each_table(path, comments: false)
    sources.require_file!(path)
    with_text(path) do |io|
      header = nil
      io.each_line do |line|
        next if comments && line.start_with?("#") && !line.include?("\t")
        if header.nil?
          next unless line.include?("\t")
          header = line.chomp.sub(/\A#(?=[A-Za-z])/, "").split("\t", -1)
          next
        end
        # Split, not CSV.parse_line. A tab-separated file cannot carry a tab
        # inside a field, so there is nothing for a quote character to protect,
        # and running the CSV parser over these lines only creates the chance of
        # a stray `"` in a disease name being read as an opening quote. -1 keeps
        # trailing empty columns, which several of these files rely on.
        values = line.chomp.split("\t", -1)
        yield header.zip(values).to_h
      end
    end
  end

  def each_csv_after_header(path, first_column)
    headers = nil
    CSV.foreach(path) do |values|
      if headers.nil?
        headers = values if values.first == first_column
        next
      end
      next if values.first.to_s.start_with?("+") || values.compact.empty?
      yield headers.zip(values).to_h
    end
  end

  def with_text(path)
    if path.end_with?(".gz", ".bgz")
      io = IO.popen([ "gzip", "-dc", path ])
      yield io
      io.close
      raise "gzip failed for #{path}" unless $?.success?
    else
      File.open(path, "r") { |io| yield io }
    end
  ensure
    io&.close unless io&.closed?
  end

  def each_obo_term(path)
    current = nil
    File.foreach(path) do |line|
      line = line.chomp
      if line == "[Term]"
        yield current if current
        current = {}
      elsif line.start_with?("[")
        yield current if current
        current = nil
      elsif current && (match = line.match(/\A([^:]+):\s*(.*)\z/))
        key = match[1]
        value = match[2]
        value = value[/\A"(.*)"(?:\s|\z)/, 1] || value if %w[def synonym].include?(key)
        if current.key?(key)
          current[key] = Array(current[key]) << value
        else
          current[key] = value
        end
      end
    end
    yield current if current
  end

  def prefixed(prefix, value)
    value.present? ? "#{prefix}:#{value}" : nil
  end

  def normalized_xrefs(values)
    Array(values).filter_map { |value| value.to_s.split(/\s+/, 2).first.presence }.uniq
  end
end
