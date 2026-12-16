# One positional feature of one human protein, from UniProt (E5).
#
# **Which feature types, and why.** ACMG PM1 is "located in a mutational hot spot
# and/or critical and well-established functional domain". Checked against the two
# variants the NeWGS paper assigns PM1 to, before this was built:
#
#   SCN2A p.Asn883His  UniProt's only DOMAIN on SCN2A is IQ at 1905-1934, so a
#                      domain-only rule matches nothing. Residue 883 sits inside
#                      TRANSMEM 880..898 — a named pore-lining helix of repeat II.
#                      Excluding transmembrane segments would have missed the one
#                      case this criterion exists for in a channelopathy.
#   PPP2R5D p.Glu198Lys  In **no** UniProt feature of any type. Its PM1 is the hot
#                      spot half of the criterion — recurrent pathogenic variants
#                      at the residue — which needs protein-keyed ClinVar (E4) and
#                      is not what this table answers.
#
# So the set is DOMAIN, TRANSMEM, ACT_SITE, BINDING and MOTIF. REGION is excluded:
# it is dominated by "Disordered" spans, which are the opposite of a critical
# functional domain, and admitting the type to catch the few named ones would
# assert PM1 across large unstructured stretches of most proteins.
class ProteinFeature < ApplicationRecord
  # Ordered strongest first, which is the order a reader should see them in.
  ACTIVE_SITE = "ACT_SITE".freeze
  BINDING     = "BINDING".freeze
  DOMAIN      = "DOMAIN".freeze
  MOTIF       = "MOTIF".freeze
  TRANSMEM    = "TRANSMEM".freeze
  TYPES = [ ACTIVE_SITE, BINDING, DOMAIN, MOTIF, TRANSMEM ].freeze

  # How a feature type reads in an evidence string. UniProt's own vocabulary is
  # abbreviated for a file format, not for a reviewer.
  LABELS = {
    ACTIVE_SITE => "active site", BINDING => "binding site", DOMAIN => "domain",
    MOTIF => "motif", TRANSMEM => "transmembrane helix"
  }.freeze

  # A feature covering more of the protein than this is not "well-established and
  # critical" in the sense PM1 means — it is a description of the whole molecule.
  # The share that decided is reported in the evidence string either way, so a
  # reviewer can disagree with the number rather than only with the verdict.
  MAX_SHARE_OF_PROTEIN = 0.5

  # The types PM1 may be asserted from, and it is a short list on purpose.
  #
  # ACMG's own wording is "critical and well-established functional domain (e.g.,
  # **active site of an enzyme**) without benign variation". Both halves matter:
  # the example calibrates what counts, and the benign-variation clause is what
  # stops every annotated domain qualifying.
  #
  # Measured against the ten SNVs the NeWGS paper published, before this list was
  # narrowed: matching on any feature type fired PM1 on **five** of them where the
  # curators assigned it to two — an EGF-like repeat in STAB2, a PKD domain in
  # SORCS2, a calponin-homology domain in DST, an NLS motif in CFL2. At moderate
  # strength that is enough to carry SORCS2 from VUS to likely pathogenic on a
  # candidate gene. Even downgraded to supporting it still does.
  #
  # So domain, transmembrane and motif matches are *recorded* — a reviewer wants
  # to see them, and E4's ClinVar index will need them — but they are not asserted
  # as PM1. An active or binding site is a single residue whose mechanism is the
  # reason the residue is annotated at all, which is the thing ACMG's example
  # names.
  ASSERTABLE_TYPES = [ ACTIVE_SITE, BINDING ].freeze

  validates :gene_symbol, :uniprot_accession, :feature_type, presence: true
  validates :feature_type, inclusion: { in: TYPES }
  validates :start_pos, :end_pos, numericality: { only_integer: true, greater_than: 0 }

  scope :covering, ->(symbol, position) {
    where(gene_symbol: symbol.to_s.upcase)
      .where("start_pos <= :p AND end_pos >= :p", p: position)
  }

  def length = end_pos - start_pos + 1

  # nil when the protein length is unknown, which is not the same as 0 — the
  # caller has to be able to tell "this feature is small" from "nobody recorded
  # how long the protein is".
  def share_of_protein
    return nil if protein_length.nil? || protein_length.zero?

    (length.to_f / protein_length).round(4)
  end

  def specific?
    share = share_of_protein
    share.nil? || share <= MAX_SHARE_OF_PROTEIN
  end

  # Enough on its own for PM1, as distinct from worth showing a reviewer.
  def assertable? = ASSERTABLE_TYPES.include?(feature_type) && specific?

  def label = LABELS.fetch(feature_type, feature_type.downcase)

  # What lands in the allele payload, and therefore what AcmgEvidence reads. Here
  # rather than in the annotator so a spec asserting PM1 can build the same shape
  # from the same rows instead of restating it.
  def to_payload
    {
      "type" => feature_type, "name" => name,
      "start" => start_pos, "end" => end_pos,
      "share_of_protein" => share_of_protein, "specific" => specific?,
      "assertable" => assertable?, "describe" => describe
    }
  end

  # "transmembrane helix S5 of repeat II (880-898)" — everything a reviewer needs
  # to look it up themselves.
  def describe
    named = name.presence ? "#{label} #{name}" : label
    "#{named} (#{start_pos}-#{end_pos})"
  end
end
