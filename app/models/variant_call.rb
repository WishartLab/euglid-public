# One sample's genotype for one allele. The per-sample half of the model; site-level
# QC lives on RunVariant.
class VariantCall < ApplicationRecord
  HOM_REF = "hom_ref".freeze
  HET     = "het".freeze
  HOM_ALT = "hom_alt".freeze
  HEMI    = "hemi".freeze
  MISSING = "missing".freeze
  ZYGOSITIES = [ HOM_REF, HET, HOM_ALT, HEMI, MISSING ].freeze

  belongs_to :analysis_run
  belongs_to :sample
  belongs_to :allele

  validates :zygosity, inclusion: { in: ZYGOSITIES }, allow_blank: true

  # An explicit, confident hom-ref call — the only thing that may satisfy "parent is
  # hom-ref" in de novo derivation. A no-call (./.) must never count. Thresholds are
  # the deriver's; this just encodes "called and homozygous reference".
  def confident_hom_ref?(min_depth:, min_gq:)
    self.class.confident_hom_ref?(zygosity, depth, genotype_quality, min_depth: min_depth, min_gq: min_gq,
                                  reference_segment: reference_segment?)
  end

  # Called reference by the person's own copy-number caller: a copy-neutral
  # segment covering the whole event (normalization's FORMAT/EUGLID_REF).
  def reference_segment? = format_fields.to_h["EUGLID_REF"].to_i == 1

  # The rule on bare values, for InheritanceDeriver::Call, which the ingest
  # builds before this row exists. A copy-number caller's reference segment has
  # no read depth or genotype quality; it is confident because the caller
  # segmented that stretch and called it copy-neutral.
  def self.confident_hom_ref?(zygosity, depth, genotype_quality, min_depth:, min_gq:, reference_segment: false)
    return false unless zygosity == HOM_REF

    reference_segment || (depth.to_i >= min_depth && genotype_quality.to_i >= min_gq)
  end

  def no_call?
    zygosity == MISSING || genotype.blank? || genotype.include?(".")
  end

  # Interpret a raw VCF GT allele field as a zygosity label. Mirrors the bioservice
  # genotype.py parse_zygosity so the ingest and the native VCF path agree.
  def self.zygosity_from_gt(gt)
    return nil if gt.blank?
    alleles = gt.tr("|", "/").split("/")
    called  = alleles.reject { |a| a == "." }
    return MISSING if called.empty?
    if alleles.size == 1                      # haploid (chrX/Y male, mito)
      return called.first == "0" ? HOM_REF : HEMI
    end
    # Half-called (./1, ./0): one allele carried makes a carrier, none says
    # nothing. VcfTableIngester#alt_zygosity explains why neither is haploid.
    if called.size < alleles.size
      return called.any? { |a| a != "0" } ? HET : MISSING
    end
    distinct = called.uniq
    return HOM_REF if distinct == [ "0" ]
    return HOM_ALT if distinct.size == 1      # 1/1, 2/2
    HET                                       # 0/1, 1/2 (compound het)
  end
end
