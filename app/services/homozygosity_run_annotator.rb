# Runs of homozygosity in the proband and, in a trio, uniparental disomy
# (bioservice/tools/homozygosity.py; docs/VARIANT_PIPELINE.md, "Runs of
# homozygosity and UPD").
#
# Two published tools decide: bcftools roh for the runs and Clinical Genomics'
# upd for UPD. This stage asks for them once the run's samples have their roles,
# so a trio in one multi-sample VCF is served as well as three separate files,
# and keeps the answer as its receipt (`tool_versions["_homozygosity"]`), which
# the results page lists and the "Is this the cause?" summary reads.
#
# Long runs across the genome suggest related parents, which makes a homozygous
# recessive cause more likely; one long run alone, or a UPD region, can make a
# variant homozygous with only one parent a carrier.
class HomozygosityRunAnnotator < RunAnnotator
  WORK_DIR = "homozygosity".freeze

  def annotate!
    started = Time.current
    samples = run.samples.order(:ordinal).to_a
    proband = samples.find { |sample| sample.pedigree_role == Sample::PROBAND } || (samples.first if samples.one?)
    unless proband
      raise PreflightError, "run #{run.id} names no proband among its #{samples.size} samples, " \
                            "so there is nobody whose runs of homozygosity to call"
    end
    mother = samples.find { |sample| sample.pedigree_role == Sample::MOTHER }
    father = samples.find { |sample| sample.pedigree_role == Sample::FATHER }

    answer = BioServiceClient.homozygosity(
      vcf_path: source_vcf, work_dir: work_directory, proband: proband.name,
      mother: mother&.name, father: father&.name
    )
    raise PreflightError, answer["error"].presence || "the homozygosity analysis did not run" unless answer["success"]

    receipt(processed: 0, matched: 0, fields: [], started: started,
            "storage" => "bioservice", "proband" => proband.name,
            "roh" => answer["roh"], "upd" => answer["upd"], "tool_seconds" => answer["seconds"])
  rescue BioServiceClient::Unavailable => e
    raise PreflightError, "the bioservice that runs bcftools roh and upd could not be reached (#{e.message})"
  end

  private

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
