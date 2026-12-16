# Derives a study_design from the samples present in a submission plus any assigned
# pedigree roles. We never infer a family relationship from a filename — role hints
# from column prefixes (_C_/_M_/_F_) are suggestions the form shows and the user can change. This class
# only turns a confirmed/known sample set into the design that gates capabilities.
class StudyDesignResolver
  # roles: array of pedigree_role strings (nil allowed) aligned to samples, in
  # column order. sample_count: total samples (>= roles.size). When roles are
  # unknown, design falls back to count-based defaults (1 => singleton, many =>
  # cohort) so ingest always yields a valid, honest design.
  def self.resolve(sample_count:, roles: [])
    new(sample_count: sample_count, roles: roles).resolve
  end

  def initialize(sample_count:, roles: [])
    @sample_count = sample_count.to_i
    @roles = Array(roles).map { |r| r.to_s.presence }
  end

  def resolve
    return AnalysisRun::SITES_ONLY if @sample_count.zero?
    return AnalysisRun::SINGLETON  if @sample_count == 1

    parents = @roles.count { |r| Sample::PARENT_ROLES.include?(r) }
    proband = @roles.count { |r| r == Sample::PROBAND }

    if @sample_count == 2
      # A proband + one parent is a duo; two unrelated samples are a small cohort.
      return AnalysisRun::DUO if parents >= 1 && proband >= 1
      return AnalysisRun::COHORT
    end

    if @sample_count == 3 && parents == 2 && proband >= 1
      return AnalysisRun::TRIO
    end

    # 3+ with a proband and at least one parent is an (extended) family; 4 exactly
    # with two parents is the quad shorthand. Everything else many-sampled with no
    # family structure is a cohort.
    if proband >= 1 && parents >= 1
      return AnalysisRun::QUAD if @sample_count == 4 && parents == 2
      return AnalysisRun::EXTENDED_FAMILY
    end

    AnalysisRun::COHORT
  end

  # Best-effort role suggestion from a TCAG-style sample id (…_C_… proband,
  # …_M_… mother, …_F_… father), or nil when there is no clear hint.
  # VariantTableIngester#effective_role gives it to a sample of a multi-sample
  # file that neither the form nor a PED file names, and the web form shows it in
  # that sample's role picker beforehand (suggestedRole in
  # app/javascript/lib/vcf_header.js; keep the two in step).
  def self.suggest_role(sample_name)
    case sample_name.to_s
    when /_C_/ then Sample::PROBAND
    when /_M_/ then Sample::MOTHER
    when /_F_/ then Sample::FATHER
    end
  end
end
