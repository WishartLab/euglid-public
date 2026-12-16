# Versioned column map for an external annotated-table format. Auto-detected by
# column_signature. `mapping` is { source_column => { "field" =>, "type" =>,
# "role" =>, "sample_field" => } }. See VARIANT_PIPELINE.md runbooks for adding one.
require "digest"

class AnnotationProfile < ApplicationRecord
  # Roles decide where a column lands in the canonical schema.
  ROLE_LOCUS       = "locus".freeze        # alleles (chrom/pos/ref/alt/type)
  ROLE_SITE_QC     = "site_qc".freeze      # run_variants typed column
  ROLE_GENOTYPE    = "genotype".freeze     # variant_calls (per-sample block)
  ROLE_ANNOTATION  = "annotation".freeze   # allele_annotations.payload
  ROLE_SAMPLE_META = "sample_meta".freeze  # samples
  ROLE_DERIVED     = "derived".freeze      # run_variants derived (pp_dnm, dng_*)
  ROLE_IGNORE      = "ignore".freeze
  ROLES = [ ROLE_LOCUS, ROLE_SITE_QC, ROLE_GENOTYPE, ROLE_ANNOTATION,
            ROLE_SAMPLE_META, ROLE_DERIVED, ROLE_IGNORE ].freeze

  has_many :analysis_runs, dependent: :nullify

  validates :key, presence: true
  validates :version, presence: true, uniqueness: { scope: :key }
  validates :column_signature, presence: true

  # Stable signature of a header. Per-sample columns carry the family-specific sample
  # name (`NEWGS01_C_00_0001:GQ`), which differs between files, so they are collapsed
  # to their distinct field suffixes before hashing — making the signature stable
  # across families. `sample_pattern` (a named-capture regex from the profile,
  # capturing :field) says which columns are per-sample; anything not matching —
  # including single-column namespaces like `DNG_exact:PP_DNM` — is kept verbatim.
  # Sorting makes it order-independent.
  def self.signature_for(columns, sample_pattern: nil)
    re = sample_pattern ? Regexp.new(sample_pattern) : nil
    stable   = []
    suffixes = []
    columns.each do |c|
      c = c.to_s.strip
      next if c.empty?
      if re && (m = re.match(c))
        suffixes << (m.names.include?("field") ? m[:field] : c.split(":").last)
      else
        stable << c
      end
    end
    Digest::SHA256.hexdigest((stable + suffixes.uniq).sort.join("\n"))
  end

  def sample_pattern
    mapping["sample_column_pattern"]
  end

  def matches?(columns)
    column_signature == self.class.signature_for(columns, sample_pattern: sample_pattern)
  end

  # Newest profile whose own pattern reproduces the stored signature for this header.
  # Iterating is fine — there are only a handful of profiles — and it sidesteps the
  # chicken-and-egg of needing a profile's pattern to compute the key that finds it.
  #
  # Falls back to a required-column match, and only for profiles that declare one.
  # A signature is a fingerprint of a file somebody actually had — which is the
  # right test for `tcag_annovar`, whose ~160 columns were copied from a real
  # delivery. It is the wrong test for a format nobody here holds a specimen of:
  # `tcag_cnv` is reconstructed from the columns the published methods name, and an
  # exact-header rule would ship a profile that can never fire. So a profile may
  # instead declare the columns without which its mapping means nothing, and match
  # a header that contains all of them.
  #
  # Exact always wins over subset, and a subset match needs every required column,
  # so the looser route cannot steal a header the strict one recognises.
  def self.resolve(columns)
    profiles = order(version: :desc).to_a
    profiles.find { |p| p.matches?(columns) } ||
      profiles.find { |p| p.satisfied_by?(columns) }
  end

  # True when this profile declares required columns and the header has all of
  # them. False — never true — when it declares none: a profile with no stated
  # minimum would match every header it was asked about.
  def satisfied_by?(columns)
    required = Array(mapping["required_columns"])
    return false if required.empty?

    present = columns.map { |c| c.to_s.strip }.to_set
    required.all? { |c| present.include?(c) }
  end
end
