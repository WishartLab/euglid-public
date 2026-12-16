# A distinct variant, global and deduplicated across runs by allele_hash. Enables
# annotation caching and internal allele frequency. Assembly identity is carried in
# the hash, so a GRCh37 and a GRCh38 variant at the same coordinates are distinct
# alleles by construction.
require "digest"

class Allele < ApplicationRecord
  SNV   = "SNV".freeze
  MNV   = "MNV".freeze
  INS   = "INS".freeze
  DEL   = "DEL".freeze
  INDEL = "INDEL".freeze
  DUP   = "DUP".freeze
  INV   = "INV".freeze
  BND   = "BND".freeze
  CNV   = "CNV".freeze

  # VCF's `*` ALT: the allele is absent here because an upstream deletion removed
  # it. A placeholder for an event recorded elsewhere in the file, not a variant
  # of its own — so it is neither a deletion to score nor a second hit to pair.
  # Classified by REF/ALT length it looked like both: run 5 carried 765 of them,
  # 118 called DEL and 647 SNV, 39 given a cnv_kind, 22 in a compound-het group,
  # each one double-counting the deletion that created it.
  SPANNING = "SPANNING".freeze
  # A repeat genotyped by length (ExpansionHunter's `<STR12>`: twelve copies of
  # the repeat unit). Not a deletion or a duplication of the span it covers, so it
  # must not be scored as copy number; nothing here annotates it yet.
  STR = "STR".freeze
  VARIANT_CLASSES = [ SNV, MNV, INS, DEL, INDEL, DUP, INV, BND, CNV, SPANNING, STR ].freeze

  # The ALT that means it.
  SPANNING_ALT = "*".freeze

  # A gVCF's reference-block allele: "any allele not listed". Normalization drops
  # it; a record that still carries one is a gVCF that skipped normalization.
  GVCF_PLACEHOLDER_ALTS = %w[<NON_REF> <*>].freeze

  belongs_to :genome,     optional: true
  belongs_to :chromosome, optional: true

  has_many :run_variants,        dependent: :destroy
  has_many :variant_calls,       dependent: :destroy
  has_many :allele_annotations,  dependent: :destroy
  has_many :variant_assessments, dependent: :destroy

  validates :assembly_accession, :chromosome_accession, :pos, :end_pos, :ref, :alt,
            presence: true
  validates :allele_hash, presence: true, uniqueness: true
  validates :variant_class, inclusion: { in: VARIANT_CLASSES }

  # THE canonical allele key. sha256 over a colon-joined, assembly-qualified tuple.
  #
  # A symbolic allele (`<DEL>`, `<DUP>`, `<CNV>`) names what happened, not where
  # it ends, so its END is part of the key. Without it a 4 kb and an 8 kb
  # deletion starting at the same base were one allele: in a trio the second
  # person's call was dropped as a repeat of the first, and DRAGEN snaps CNV
  # boundaries to bins, so family members share start positions often. Sequence
  # alleles carry their extent in REF and ALT and are keyed as before.
  def self.canonical_hash(assembly_accession:, chromosome_accession:, pos:, ref:, alt:, end_pos: nil)
    parts = [ assembly_accession, chromosome_accession, pos, ref, alt ]
    parts << end_pos if end_pos && alt.to_s.start_with?("<")
    Digest::SHA256.hexdigest(parts.join(":"))
  end
end
