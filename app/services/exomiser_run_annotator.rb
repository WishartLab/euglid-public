require "csv"

# Ranks a run's variants by how well each gene explains the patient's
# phenotype, with Exomiser (Smedley et al. 2015; bioservice/tools/exomiser.py).
#
# The ranking is Exomiser's and none of it is computed here. This stage hands it
# the whole VCF the run was ingested from, the family and the proband's HPO
# terms, and writes what its tables say onto each allele. `exomiser_rank` is the
# rank of the gene the variant counts towards, under the mode of inheritance that
# ranked it highest; `sort=exomiser` reads the list in that order
# (CandidateRanking).
#
# **The whole file, not EUGLID's candidates.** Exomiser is built to see the whole
# callset and do its own narrowing. Given only the cascade's candidates, a causal
# variant the cascade missed could never be ranked, and a miss by either set of
# filters lost the answer. So Exomiser ranks the file, and the contributing
# variants of its top TOP_GENES genes join the candidate list even where no pass
# surfaced them, stamped `exomiser` as a cascade stamps its own name
# (PassRunner). Re-running a cascade leaves that stamp alone, and re-running this
# stage replaces it. It runs before every other evidence stage so that what it
# surfaces gets ClinVar, gene evidence and an ACMG suggestion like any candidate
# (LocalRunAnnotation).
#
# **Three states, as PhenotypeMatch has.** The key is absent when Exomiser never
# ran for the run (no phenotype, or no Exomiser on the host). It is present and
# null on a candidate Exomiser did not rank: its own filters (frequency for the
# mode of inheritance, variant effect, allele balance, the caller's FILTER, fit
# with the family's genotypes) set it aside, and in the PASS_ONLY mode its
# authors advise for genomes it does not say which. It is a number when it did.
# A variant Exomiser ranked carries its fields whether or not it is a candidate,
# so a benchmark reads Exomiser's rank over the whole file.
#
# ACMG PP4 and ClinGen CNV section 5 read Exomiser's own PP4 call where it made
# one, and PhenotypeMatch where it did not (AcmgEvidence#pp4).
class ExomiserRunAnnotator < RunAnnotator
  FIELDS = %w[
    exomiser_rank exomiser_gene exomiser_moi exomiser_score exomiser_phenotype_score
    exomiser_variant_score exomiser_p_value exomiser_contributing exomiser_disease
    exomiser_phenotype_evidence exomiser_acmg_classification exomiser_acmg_evidence
  ].freeze
  # The cascade stamp on what Exomiser adds to the candidate list.
  TEMPLATE = "exomiser".freeze
  # How many of Exomiser's genes contribute variants to the list. The phenotype
  # tools are compared on the first ten; fifty leaves room for a cause ranked
  # lower without turning the list into Exomiser's whole output.
  TOP_GENES = Integer(ENV.fetch("EXOMISER_TOP_GENES", 50))
  # The columns read from Exomiser's two tables; a table without them is not one
  # this stage knows, and stops it.
  VARIANT_COLUMNS = %w[RANK GENE_SYMBOL MOI VCF_ID FILTER CONTRIBUTING_VARIANT].freeze
  GENE_COLUMNS = %w[GENE_SYMBOL MOI].freeze
  PASSED = "PASS".freeze
  UNRANKED_MOI = "ANY".freeze

  # Exomiser's phenotype evidence names every matched term pair for a gene and
  # runs to kilobytes; the panel shows the start and its own report has the rest.
  EVIDENCE_LIMIT = 600
  WORK_DIR = "exomiser".freeze

  # Kept for callers that parsed IDs through this class (VariantIdentity is the one).
  def self.parse_id(vcf_id) = VariantIdentity.parse(vcf_id)

  def annotate!
    started = Time.current
    terms = Array(run.phenotype_terms).map { |term| term.to_s.strip.upcase }.reject(&:empty?).uniq
    if terms.empty?
      raise PreflightError,
            "run #{run.id} carries no phenotype terms, and Exomiser ranks by phenotype. Submit HPO " \
            "terms with the file, or set them with `rake variants:phenotype RUN=#{run.id} TERMS=HP:0001250,...`."
    end
    proband = proband_sample
    candidates = enrichment_scope(run.run_variants).pluck(:allele_id)
    source = source_vcf
    work_dir = work_directory

    answer = BioServiceClient.exomiser(
      vcf_path: source, work_dir: work_dir, proband: proband.name, sex: proband.sex,
      pedigree: pedigree(proband), hpo_terms: terms
    )
    unless answer["success"]
      # No Exomiser on the host, or a family it cannot be given: a nameable reason
      # this stage cannot run, which is a skip and not a fault.
      raise PreflightError, answer["error"].presence || "Exomiser did not run"
    end

    ranked = read_tables(answer.fetch("variants_path"), answer.fetch("genes_path"))
    # Only now, with an answer in hand: a host that cannot run Exomiser today
    # leaves the ranking a run already has.
    retract_run_fields!(FIELDS)
    patches = candidates.to_h { |allele_id| [ allele_id, { "exomiser_rank" => nil } ] }.merge(ranked)
    writer.merge!(patches)
    surfaced = surface!(ranked)
    publish_available_fields!(FIELDS)

    receipt(
      processed: candidates.size, matched: candidates.count { |id| ranked.key?(id) },
      fields: FIELDS, started: started,
      "storage" => "exomiser", "match_method" => "vcf_id",
      "variants_ranked" => ranked.size, "surfaced" => surfaced, "top_genes" => TOP_GENES,
      "exomiser" => answer["receipt"],
      "report_path" => answer["report_path"]
    )
  rescue BioServiceClient::Unavailable => e
    raise PreflightError, "the bioservice that runs Exomiser could not be reached (#{e.message})"
  end

  # { allele_id => payload patch } for the run's alleles in Exomiser's tables. A
  # variant is listed once for each gene and mode of inheritance it was scored
  # under; the row kept is the best-ranked, and among equals the one that
  # counted towards its gene's score.
  def read_tables(variants_path, genes_path)
    evidence = gene_evidence(genes_path)
    best = {}
    each_row(variants_path, required: VARIANT_COLUMNS) do |row|
      rank = integer(row["RANK"])
      next unless rank && ranked?(row)

      order = [ rank, row["CONTRIBUTING_VARIANT"] == "1" ? 0 : 1 ]
      key = row["VCF_ID"]
      next if best[key] && (best[key].first <=> order) <= 0

      best[key] = [ order, row ]
    end
    alleles = allele_ids_for(best.keys)
    best.each_with_object({}) do |(key, (_, row)), out|
      allele_id = alleles[key] or next
      out[allele_id] = patch_for(row, evidence[gene_key(row)])
    end
  end

  private

  # Exomiser ranked the variant: it passed every filter under a real mode of
  # inheritance.
  def ranked?(row)
    row["FILTER"] == PASSED && row["MOI"] != UNRANKED_MOI
  end

  def allele_ids_for(ids) = VariantIdentity.allele_ids(run, ids)

  # Stamps the contributing variants of Exomiser's top TOP_GENES genes that no
  # cascade surfaced, after clearing this stage's previous stamps. A variant a
  # pass already claimed keeps that claim, as between cascades (PassRunner).
  # Returns how many it stamped.
  def surface!(ranked)
    run.run_variants.where(first_pass_template: TEMPLATE).update_all(first_pass_ordinal: nil, first_pass_template: nil)
    top = ranked.select { |_, patch| patch["exomiser_contributing"] && patch["exomiser_rank"] <= TOP_GENES }.keys
    return 0 if top.empty?

    run.run_variants.where(allele_id: top, first_pass_ordinal: nil)
       .update_all(first_pass_ordinal: 1, first_pass_template: TEMPLATE)
  end

  def source_vcf
    AnnotatedVcfExport.for(run, scope: "candidates").source_vcf
  rescue AnnotatedVcfExport::Unavailable => e
    raise PreflightError, e.message
  end

  def patch_for(row, phenotype_evidence)
    disease = nullable(row["EXOMISER_ACMG_DISEASE_ID"]) &&
              { "id" => row["EXOMISER_ACMG_DISEASE_ID"], "name" => nullable(row["EXOMISER_ACMG_DISEASE_NAME"]) }.compact
    {
      "exomiser_rank" => integer(row["RANK"]),
      "exomiser_gene" => nullable(row["GENE_SYMBOL"]),
      "exomiser_moi" => nullable(row["MOI"]),
      "exomiser_score" => float(row["EXOMISER_GENE_COMBINED_SCORE"]),
      "exomiser_phenotype_score" => float(row["EXOMISER_GENE_PHENO_SCORE"]),
      "exomiser_variant_score" => float(row["EXOMISER_VARIANT_SCORE"]),
      "exomiser_p_value" => float(row["P-VALUE"]),
      "exomiser_contributing" => row["CONTRIBUTING_VARIANT"] == "1",
      "exomiser_disease" => disease,
      "exomiser_phenotype_evidence" => phenotype_evidence,
      "exomiser_acmg_classification" => nullable(row["EXOMISER_ACMG_CLASSIFICATION"]).then { |v| v == "NOT_AVAILABLE" ? nil : v },
      "exomiser_acmg_evidence" => nullable(row["EXOMISER_ACMG_EVIDENCE"])&.split(/[,&]/)&.map(&:strip)&.reject(&:empty?)
    }.compact
  end

  def gene_key(row) = [ row["GENE_SYMBOL"], row["MOI"] ]

  # [gene symbol, MOI] => the human phenotype evidence Exomiser gives for it: the
  # disease it matched and the pairs of patient and disease terms.
  def gene_evidence(path)
    found = {}
    each_row(path, required: GENE_COLUMNS) do |row|
      text = nullable(row["HUMAN_PHENO_EVIDENCE"])&.strip&.chomp(",")
      found[gene_key(row)] = text.truncate(EVIDENCE_LIMIT) if text.present?
    end
    found
  end

  # Exomiser's tables are tab-separated with a `#`-led header and unquoted text.
  def each_row(path, required:)
    header = nil
    File.foreach(path, chomp: true) do |line|
      next if line.empty?

      cols = line.split("\t", -1)
      if header.nil?
        header = cols.map { |name| name.delete_prefix("#") }
        missing = required - header
        raise StageError, "#{File.basename(path)} lacks #{missing.join(', ')}: not an Exomiser table this stage knows" if missing.any?
        next
      end
      yield header.zip(cols).to_h
    end
  end

  def proband_sample
    samples = run.samples.order(:ordinal).to_a
    proband = samples.find { |sample| sample.pedigree_role == Sample::PROBAND } || (samples.first if samples.one?)
    return proband if proband

    raise PreflightError,
          "run #{run.id} names no proband among its #{samples.size} samples, so there is nobody " \
          "whose phenotype Exomiser could rank the variants against"
  end

  # One PED row per sample column. The proband's parents are the samples with
  # those roles, and a sibling shares them. Whoever carries the phenotype is
  # affected; nobody else's status is assumed.
  def pedigree(proband)
    samples = run.samples.order(:ordinal).to_a
    return [] if samples.one?

    father = samples.find { |sample| sample.pedigree_role == Sample::FATHER }&.name
    mother = samples.find { |sample| sample.pedigree_role == Sample::MOTHER }&.name
    family = samples.filter_map(&:family_id).first.presence || "FAM1"
    samples.map do |sample|
      child = sample == proband || sample.pedigree_role == Sample::SIBLING
      {
        name: sample.name, family: sample.family_id.presence || family,
        father: (father if child), mother: (mother if child),
        sex: sample.sex.presence || PedigreeFile::ROLE_SEX[sample.pedigree_role],
        affected: sample == proband ? true : sample.affected
      }.compact
    end
  end

  def work_directory
    base = JobArtifacts.upload_dir(run.job)
    raise PreflightError, "run #{run.id}'s job has no upload directory to run Exomiser in" if base.blank?

    File.join(base, WORK_DIR).tap { |dir| FileUtils.mkdir_p(dir) }
  end
end
