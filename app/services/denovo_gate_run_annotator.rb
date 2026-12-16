# Asks the reads whether each de novo call holds (bioservice/tools/denovo_gate.py;
# docs/VARIANT_PIPELINE.md, "The de novo gate").
#
# InheritanceDeriver labels a variant `de_novo` from the genotypes alone: the
# proband carries it and both parents are confidently called reference. It reads
# neither the child's allele balance nor a parent's alt reads, so a site where a
# parent shows the allele in a read or two, or where the child's "het" is three
# reads of thirty, is labelled de novo all the same. One published tool answers
# that: slivar's `denovo()` and `x_denovo()` (Pedersen et al., npj Genomic
# Medicine 2021), run with slivar's own thresholds (TEST_WORDS).
#
# A call that fails is relabelled `de_novo_low_support`, never dropped: it ranks
# with `de_novo_unconfirmed` (CandidateRanking), earns no de novo points
# (AcmgEvidence#ps2_or_pm6), and "Is this the cause?" says to check the reads. A
# call labelled `de_novo_low_support` that now passes (a newer slivar, a corrected
# file) goes back to `de_novo`, so re-running the stage is safe. Small variants
# only (CallConfidence.small?): a copy-number or structural call, symbolic
# (`<DEL>`, `<INS>`) or a breakend, has no allele depths to test, and keeps its
# label.
#
# Runs after the family check and before the ACMG suggester, so the suggester
# reads the label the reads support. The passes ran earlier, at ingest; they hold
# both labels to the same 0.1% cut-off, so relabelling changes no pass result.
class DenovoGateRunAnnotator < RunAnnotator
  WORK_DIR = "denovo_gate".freeze
  # slivar v0.3.1's config and functions, in words, for the reasons the ACMG
  # suggester and the results page give.
  TEST_WORDS = "each of the three with genotype quality of at least 20 and at least 6 reads, the child's " \
               "allele balance 0.2 to 0.8, each parent's below 0.02, and fewer than 2 alt reads in the " \
               "parents together; on a son's X, quality of at least 10 and balance above 0.3".freeze
  GATED = [ RunVariant::DE_NOVO, RunVariant::DE_NOVO_LOW_SUPPORT ].freeze
  ROLES = [ Sample::PROBAND, Sample::MOTHER, Sample::FATHER ].freeze

  def annotate!
    started = Time.current
    trio = ROLES.map { |role| run.samples.find_by(pedigree_role: role) }
    unless trio.all?
      raise PreflightError, "run #{run.id} has no proband with both parents, so no call is de novo to test"
    end

    answer = BioServiceClient.denovo_gate(
      vcf_path: source_vcf, work_dir: work_directory,
      samples: trio.map { |sample| { name: sample.name, role: sample.pedigree_role, sex: sample_sex(sample) } }
    )
    raise PreflightError, answer["error"].presence || "the de novo gate did not run" unless answer["success"]
    raise PreflightError, answer["skipped"] if answer["skipped"].present?

    passing = passing_keys(answer["passing_path"])
    outcome = relabel!(passing)
    receipt(processed: outcome[:tested], matched: outcome[:kept], fields: [], started: started,
            "storage" => "bioservice", "tool" => "slivar #{answer['version']}".strip,
            "functions" => answer["functions"], "config" => answer["config"], "expressions" => answer["expressions"],
            "candidates" => answer["candidates"], "passed" => answer["passed"],
            "reference_block_calls" => answer["reference_block_calls"],
            "kept" => outcome[:kept], "lowered" => outcome[:lowered], "restored" => outcome[:restored],
            "not_tested" => outcome[:not_tested], "tool_seconds" => answer["seconds"])
  rescue BioServiceClient::Unavailable => e
    raise PreflightError, "the bioservice that runs slivar could not be reached (#{e.message})"
  end

  private

  # {kept:, lowered:, restored:, tested:, not_tested:}. `tested` is every small
  # variant labelled de novo either way; `not_tested` the copy-number and
  # structural calls labelled de novo, which keep their label.
  def relabel!(passing)
    labelled = run.run_variants.joins(:allele).where(inheritance: GATED)
    rows = labelled.where(alleles: { variant_class: CallConfidence::SMALL_CLASSES })
                   .pluck("run_variants.id", "run_variants.inheritance", "alleles.chrom_label", "alleles.pos",
                          "alleles.ref", "alleles.alt", "alleles.variant_class")
                   .filter_map { |*row, variant_class| row if CallConfidence.small?(variant_class, row[4], row[5]) }

    to_keep, to_lower = rows.partition { |_, _, chrom, pos, ref, alt| passing.include?(key(chrom, pos, ref, alt)) }
    restore_ids = to_keep.filter_map { |id, label, *| id if label == RunVariant::DE_NOVO_LOW_SUPPORT }
    lower_ids = to_lower.filter_map { |id, label, *| id if label == RunVariant::DE_NOVO }
    RunVariant.transaction do
      restore_ids.each_slice(10_000) { |ids| RunVariant.where(id: ids).update_all(inheritance: RunVariant::DE_NOVO) }
      lower_ids.each_slice(10_000) do |ids|
        RunVariant.where(id: ids).update_all(inheritance: RunVariant::DE_NOVO_LOW_SUPPORT)
      end
    end
    { kept: to_keep.size, lowered: lower_ids.size, restored: restore_ids.size, tested: rows.size,
      not_tested: labelled.count - rows.size }
  end

  # The records slivar passed, keyed as the run's alleles are: the contig by its
  # canonical label (VcfTableIngester's), then position and alleles.
  def passing_keys(path)
    raise PreflightError, "the de novo gate wrote no table" if path.blank?

    # The shared data directory is at the same path on every host that mounts it.
    raise PreflightError, "the de novo gate's table #{path} is not on this host" unless File.file?(path)

    File.foreach(path).each_with_object(Set.new) do |line, keys|
      next if line.start_with?("#")

      chrom, pos, ref, alt = line.chomp.split("\t")
      keys << key(Grch38Contigs.canonical_label(chrom) || chrom, pos, ref, alt)
    end
  end

  def key(chrom, pos, ref, alt) = "#{chrom}:#{pos}:#{ref}:#{alt}"

  # The sample's sex as the run holds it (declared, else inferred by the sex
  # check): x_denovo() reads it.
  def sample_sex(sample) = sample.sex.to_s.presence_in(%w[male female])

  def source_vcf
    AnnotatedVcfExport.for(run, scope: "candidates").source_vcf
  rescue AnnotatedVcfExport::Unavailable => e
    raise PreflightError, e.message
  end

  def work_directory
    base = JobArtifacts.upload_dir(run.job)
    raise PreflightError, "run #{run.id}'s job has no upload directory to work in" if base.blank?

    File.join(base, WORK_DIR).tap { |dir| FileUtils.mkdir_p(dir) }
  end
end
