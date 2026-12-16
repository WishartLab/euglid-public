# Each sample's sex for the ingest, from what the submitter declared and what
# the bioservice read off chrX, and the `_sex` receipt saying which was used.
#
# Sex matters to the ingest in one place: a male carries one X outside the
# pseudoautosomal regions, so his `1/1` there is hemizygous, and the X-linked
# label rests on that. DRAGEN writes such calls as haploid already; GATK and
# DeepVariant write them diploid unless told the sex, which is why the form asks.
#
# A declaration wins. Without one, the chrX check is used when it is clear — a
# male's share of heterozygous non-PAR calls is near 0 and a female's near one
# half (bioservice pipelines/vcf_normalize.py, _sex_check) — and the receipt says
# the sex was inferred. A declaration the check contradicts is kept, and the
# disagreement recorded: it is as likely a sample swap as a typing slip, and
# either is the submitter's to look at, not ours to overrule.
class SampleSexResolver
  INFERRED_CALLS = { "male" => PedigreeFile::MALE, "female" => PedigreeFile::FEMALE }.freeze

  # declared: {sample name => "male"|"female"|nil}; check: the normalization
  # receipt's "sex_check", or nil. Returns [{name => sex used}, {"_sex" => receipt}].
  def self.resolve(declared:, check:)
    measured = check.is_a?(Hash) ? (check["samples"] || {}) : {}
    names = (declared.keys + measured.keys).map(&:to_s).uniq
    return [ {}, {} ] if names.empty?

    used = {}
    samples = names.to_h do |name|
      stated = declared[name]
      reading = measured[name] || {}
      inferred = INFERRED_CALLS[reading["call"]]
      sex = stated || inferred
      used[name] = sex if sex
      [ name, {
        "declared" => stated,
        "inferred" => reading["call"],
        "het_fraction" => reading["het_fraction"],
        "used" => sex,
        "source" => stated ? "declared" : (inferred ? "inferred" : nil),
        "conflict" => !!(stated && inferred && stated != inferred)
      }.compact ]
    end
    receipt = { "samples" => samples }
    receipt["method"] = check["method"] if check.is_a?(Hash) && check["method"]
    [ used, { "_sex" => receipt } ]
  end
end
