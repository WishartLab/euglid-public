# Checks the declared family against the genotypes before anything reads it
# (bioservice/tools/relatedness.py; docs/VARIANT_PIPELINE.md, "The family check").
#
# One published tool measures: somalier (Pedersen et al., Genome Med 2020),
# relatedness and IBS0 for every pair of the run's samples. FamilyCheck judges
# each declared relationship with the proband against those numbers, and the
# verdict is this stage's receipt (`tool_versions["_relatedness"]`), which the
# ACMG suggester, the ClinGen CNV score, the results page and "Is this the
# cause?" read: a parent who is not the proband's withholds de novo (PS2, PM6),
# parental phase (PM3, BP2) and section 5 of the CNV score, and an affected
# relative who is not related as declared withholds PP1 and BS4 for them.
#
# Runs before the suggesters, so they see the verdict. A run with one sample, or
# with no proband among several, has no family to check and records a skip.
class RelatednessRunAnnotator < RunAnnotator
  WORK_DIR = "relatedness".freeze

  def annotate!
    started = Time.current
    samples = run.samples.order(:ordinal).to_a
    unless samples.any? { |sample| sample.pedigree_role == Sample::PROBAND } && samples.size > 1
      raise PreflightError, "run #{run.id} has #{samples.size} sample(s) and #{samples.none?(&:pedigree_role) ? 'no roles' : 'no proband'}, " \
                            "so there is no declared family to check"
    end

    answer = BioServiceClient.relatedness(
      vcf_path: source_vcf, work_dir: work_directory,
      samples: samples.map { |sample| { name: sample.name, role: sample.pedigree_role, sex: sample_sex(sample) } }
    )
    raise PreflightError, answer["error"].presence || "the relatedness check did not run" unless answer["success"]
    raise PreflightError, answer["skipped"] if answer["skipped"].present?

    family = FamilyCheck.judge(samples.map { |sample| [ sample.name, sample.pedigree_role ] }, Array(answer["pairs"]))
    receipt(processed: 0, matched: 0, fields: [], started: started,
            "storage" => "bioservice", "tool" => "somalier #{answer['version']}".strip,
            "sites" => answer["sites"], "family" => family, "pairs" => answer["pairs"],
            "tool_seconds" => answer["seconds"])
  rescue BioServiceClient::Unavailable => e
    raise PreflightError, "the bioservice that runs somalier could not be reached (#{e.message})"
  end

  private

  # The sample's sex as the run holds it (declared, else inferred by the sex
  # check); anything else leaves somalier's pedigree at "unknown".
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
