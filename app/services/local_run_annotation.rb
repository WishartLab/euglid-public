# Runs the annotation stages whose source is PostgreSQL, in the order their
# dependencies require, and records a receipt for each.
#
# The catalog stages — gnomAD, dbNSFP, ANNOVAR — are independent of one another
# and run concurrently inside the Python service. These are not. ClinVar needs
# nothing, gene evidence needs the gene symbol ANNOVAR and dbNSFP established, and
# the ACMG suggester reads all of it plus the inheritance call. Running them out
# of order does not fail; it produces an assessment built on a fraction of the
# evidence, which is worse.
#
# A stage that cannot run is recorded as skipped with its reason and does not stop
# the ones after it. Gene evidence in particular refuses to run until the
# reference knowledge is loaded, and a host that has not loaded it should still
# get ClinVar and the frequency-based ACMG criteria rather than nothing.
class LocalRunAnnotation
  # Ordered. The key is the receipt name under analysis_runs.tool_versions.
  STAGES = {
    # First, because it adds to the candidates: Exomiser ranks the whole file and
    # its top genes' variants join the list (ExomiserRunAnnotator). Everything
    # below then enriches them as it does the cascade's own, and ACMG PP4 reads
    # Exomiser's PP4 call. A run with no phenotype, or a host with no Exomiser,
    # records a skip naming which.
    "exomiser" => ExomiserRunAnnotator,
    # Also before the rest, and for the same reason: AnnotSV's likely pathogenic
    # SVs and stranger's expanded repeats join the candidates (StructuralRunAnnotator).
    "structural" => StructuralRunAnnotator,
    # Runs of homozygosity and, in a trio, uniparental disomy, on the bioservice
    # host. Run-level: its receipt holds the regions, which the results page and
    # the "Is this the cause?" summary read. A run without a proband records a skip.
    "homozygosity" => HomozygosityRunAnnotator,
    # The family as declared, checked against the genotypes with somalier, before
    # anything reads it: a parent who is not the proband's withholds de novo and
    # parental phase from both suggesters below (FamilyCheck). Run-level; a run
    # with one sample records a skip.
    "relatedness" => RelatednessRunAnnotator,
    # Each de novo call tested against the reads with slivar, after the family
    # check and before the ACMG suggester, which reads the label: a call that
    # fails becomes de_novo_low_support (DenovoGateRunAnnotator). A run without
    # a proband and both parents, or a host without slivar, records a skip.
    "denovo_gate" => DenovoGateRunAnnotator,
    # After the gate, whose label it reads: each candidate's call judged from its
    # reads and site metrics (CallConfidence). A likely artifact sinks in the
    # candidate list and leaves the leading candidates; nothing after reads it.
    "call_confidence" => CallConfidenceRunAnnotator,
    "clinvar" => ClinvarRunAnnotator,
    "clinvar_evidence" => ClinvarEvidenceRunAnnotator,
    "gene_evidence" => GeneEvidenceRunAnnotator,
    # After gene evidence because it needs the gene symbol, before both suggesters
    # because both read what it writes: ACMG PP4 and ClinGen CNV section 5 are the
    # same question — does this gene explain what the patient has — asked of a
    # sequence variant and of a copy-number call.
    "phenotype_match" => PhenotypeMatchRunAnnotator,
    # Also before the suggesters, and after the consequence annotation whose
    # per-transcript detail it parses a residue number out of. ACMG PM1 reads what
    # it writes.
    "protein_features" => ProteinFeatureRunAnnotator,
    # After protein_features, whose parse supplies the residue and the substituted
    # amino acids in ClinVar's own spelling. PS1, PM5 and PM1's hot-spot half all
    # read what this writes.
    "clinvar_protein" => ClinvarProteinRunAnnotator,
    # Reads only this database's own accumulated runs, so it has no catalog and no
    # ordering constraint beyond running before anything that filters on it.
    "internal_frequency" => InternalFrequencyRunAnnotator,
    # The two suggesters last, and they do not overlap: ACMG scores sequence
    # variants from predictors and frequency, ClinGen scores copy-number calls
    # from overlap geometry. A run of only SNVs gets skip-free zeroes from the
    # CNV stage; a run with no CNV catalogs gets a skip receipt naming why.
    "cnv_score" => ClingenCnvRunAnnotator,
    "acmg" => AcmgEvidenceRunAnnotator
  }.freeze

  # phenotype_match stays in the default set for the same reason clinvar_evidence
  # does: most runs carry no phenotype and will get a skip receipt naming the rake
  # command, which is visible. Leaving it out of the default would mean a run that
  # *did* carry one silently never used it.
  #
  # clinvar_evidence stays in the default set even though its two sources are an
  # opt-in load. A host that has not loaded them gets a skip receipt naming the
  # rake command, which is a better outcome than a stage nobody remembers to type;
  # the alternative fails quietly by never running at all.
  DEFAULT_STAGES = STAGES.keys.freeze
  # Stages that change which alleles are candidates, so they run before the
  # candidates' rows are filled from the base snapshot.
  BEFORE_BASE = %w[exomiser structural].freeze

  Outcome = Data.define(:stage, :status, :receipt, :reason) do
    def ok? = status == "complete"
  end

  def initialize(run, stages: DEFAULT_STAGES, logger: Rails.logger)
    unknown = stages.map(&:to_s) - STAGES.keys
    raise ArgumentError, "unknown stage#{'s' if unknown.size > 1}: #{unknown.join(', ')}" if unknown.any?

    @run = run
    @stages = STAGES.keys & stages.map(&:to_s)   # STAGES order wins over the caller's
    @logger = logger
  end

  # Returns [Outcome]. Receipts are written to tool_versions as each stage
  # finishes rather than in one update at the end, so an interrupted sequence
  # leaves an accurate record of what actually ran.
  def run!
    first, rest = @stages.partition { |stage| BEFORE_BASE.include?(stage) }
    outcomes = first.map { |stage| run_and_record(stage) }
    materialize_base!
    outcomes + rest.map { |stage| run_and_record(stage) }
  end

  private

  def run_and_record(stage)
    outcome = run_stage(stage)
    record!(stage, outcome)
    outcome
  end

  # Every stage reads and patches the run's own annotation rows. A run annotated
  # in reference mode keeps its catalog fields only in the shared cache, so the
  # rows of the alleles the stages will look at are filled from there first
  # (RunPayloads): the candidates, or every allele under SCOPE=all, which is the
  # scope EnrichmentScoped gives the stages themselves.
  def materialize_base!
    return unless RunPayloads.base_snapshot(@run)

    scope = @run.run_variants
    scope = scope.merge(RunVariant.enrichment_candidates) unless ENV["SCOPE"].to_s == "all"
    filled = RunPayloads.materialize!(@run, scope)
    @logger.info("run #{@run.id}: #{filled} candidate annotation rows filled from the base snapshot")
  end

  def run_stage(stage)
    receipt = STAGES.fetch(stage).new(@run).annotate!
    @logger.info("run #{@run.id}: #{stage} matched #{receipt['alleles_matched']}" \
                 "/#{receipt['alleles_processed']} in #{receipt['seconds']}s")
    Outcome.new(stage: stage, status: "complete", receipt: receipt, reason: nil)
  rescue RunAnnotator::PreflightError, ClinvarRunAnnotator::ContigMismatch => e
    # A known, nameable reason this stage cannot run on this host: the reference
    # knowledge is not loaded, or the ClinVar table is empty. Neither is a defect
    # in the run, and neither should cost the stages that follow.
    @logger.warn("run #{@run.id}: #{stage} skipped — #{e.message}")
    Outcome.new(stage: stage, status: "skipped", receipt: nil, reason: e.message)
  rescue => e
    @logger.error("run #{@run.id}: #{stage} failed — #{e.class}: #{e.message}")
    Outcome.new(stage: stage, status: "failed", receipt: nil, reason: "#{e.class}: #{e.message}")
  end

  def record!(stage, outcome)
    versions = AnalysisRun.find(@run.id).tool_versions.deep_dup
    versions["_#{stage}"] = outcome.receipt || {
      "status" => outcome.status,
      "reason" => outcome.reason,
      "completed_at" => Time.current.utc.iso8601
    }
    @run.update!(tool_versions: versions)
  end
end
