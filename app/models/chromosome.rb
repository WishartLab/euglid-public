class Chromosome < ApplicationRecord
  belongs_to :genome, optional: true

  has_many :genes, dependent: :destroy
  has_many :transcripts, dependent: :destroy

  validates :chr_accession, uniqueness: true, allow_nil: true

  # `assigned_molecule_location_type` values from the NCBI sequence report that
  # are not nuclear chromosomes. Anything else ("Chromosome", "Linkage Group",
  # or nil for a genome the backfill hasn't reached) counts as nuclear, so the
  # summary never undercounts chromosomes for want of metadata. Mirrors
  # ORGANELLE_MOLECULE_TYPES in bioservice/services/assembly_metadata.py.
  ORGANELLE_MOLECULE_TYPES = %w[
    Mitochondrion Chloroplast Plastid Apicoplast Kinetoplast
    Mitochondrial\ Plasmid Chromatophore Cyanelle Nucleomorph
  ].freeze

  scope :organelles, -> { where(molecule_type: ORGANELLE_MOLECULE_TYPES) }
  scope :nuclear,    -> { where.not(molecule_type: ORGANELLE_MOLECULE_TYPES).or(where(molecule_type: nil)) }

  # The name to show for this contig: NCBI's chromosome name (I, II, MT, 2L, X)
  # once the sequence report has been recorded, the accession until then.
  # Never a key — every lookup goes through `chr_accession`.
  def display_name
    name.presence || chr_accession
  end

  def organelle?
    ORGANELLE_MOLECULE_TYPES.include?(molecule_type)
  end

  # The fields the viewer needs to label and classify a contig, keyed by the
  # accession it already uses as the contig name. The names are also the
  # aliases the map's search box accepts (`lib/genome/locusQuery.js`).
  def as_contig
    {
      id:                chr_accession,
      name:              display_name,
      ucsc_name:         ucsc_name,
      genbank_accession: genbank_accession,
      molecule_type:     molecule_type,
      role:          role,
      assembly_unit: assembly_unit,
      length:        sequence_length
    }
  end
end
