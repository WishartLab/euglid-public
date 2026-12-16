# Known human variation on the GRCh38 reference map (X9, tracker D12): ClinVar's
# variants in the visible window, and gnomAD's constraint per gene.
#
# The data were already loaded for the human VCF workbench; the reference map
# showed none of it, even for GRCh38, which is what every human user of a genome
# browser expects to see beside the genes. ClinVar's own classification is what
# is shown, never EUGLID's suggestion: on the reference map there is no upload and
# no suggestion to show.
class KnownVariation
  class Unavailable < StandardError; end

  # Wide enough for a gene and its neighbourhood, narrow enough that a P/LP query
  # stays a few thousand rows. The client asks only below this.
  MAX_WINDOW = 5_000_000
  MAX_VARIANTS = 5_000

  # What the track shows by default: ClinVar's pathogenic side. `all` adds
  # uncertain, conflicting and benign records.
  CLASSES = %w[pathogenic_side all].freeze

  def self.supported?(accession) = accession.to_s == Grch38Contigs::ASSEMBLY_ACCESSION

  def initialize(accession)
    raise Unavailable, "known variation is shown for the human reference GRCh38 only" unless self.class.supported?(accession)
  end

  def clinvar(contig:, start:, stop:, classes: "pathogenic_side")
    label = Grch38Contigs::ACCESSION_TO_LABEL[contig.to_s] or raise ArgumentError, "unknown GRCh38 contig #{contig}"
    start = Integer(start)
    stop = Integer(stop)
    raise ArgumentError, "stop must be greater than or equal to start" if stop < start
    raise ArgumentError, "window is wider than #{MAX_WINDOW} bp; zoom in" if stop - start + 1 > MAX_WINDOW

    scope = ClinvarVariant.where(chrom: [ label, label.delete_prefix("chr") ], pos: start..stop)
    unless classes.to_s == "all"
      scope = scope.where("clinical_significance ~* ?", "pathogenic").where.not("clinical_significance ~* ?", "conflicting|benign")
    end

    total = scope.count
    rows = scope.order(:pos).limit(MAX_VARIANTS)
                .pluck(:pos, :ref, :alt, :variation_id, :clinical_significance, :review_status, :gene_symbol, :conditions)
    {
      region: { contig: contig, label: label, start: start, stop: stop },
      classes: CLASSES.include?(classes.to_s) ? classes.to_s : "pathogenic_side",
      total: total,
      truncated: total > rows.size,
      release: ReferenceDataRelease.stamp(ClinvarRunAnnotator::RELEASE_SOURCE).values.first,
      variants: rows.map do |pos, ref, alt, variation_id, significance, review_status, gene, conditions|
        {
          pos: pos, ref: ref, alt: alt, variation_id: variation_id, significance: significance,
          stars: ClinvarVariant::REVIEW_STATUS_STARS[review_status.to_s.downcase.gsub(/[\s_,]+/, " ").strip],
          gene: gene, condition: Array(conditions).first.presence
        }
      end
    }
  end

  # One row per gene, on the transcript the gene-evidence stage reads: MANE
  # Select, then canonical, then the first. Cached per constraint load, because
  # it is the same 19,000 genes for every request.
  # The response body as JSON text, kept until gnomAD constraint is loaded again
  # (the key is the load's time) rather than for a day: building it for the
  # human genes took about 6 s, and serializing the cached hash again on every
  # request most of the rest of each reply.
  def gene_constraint_json
    loaded_at = ReferenceEvidenceRecord.where(source: "gnomad_constraint").maximum(:created_at)
    raise Unavailable, "gnomAD constraint is not loaded" if loaded_at.nil?

    Rails.cache.fetch([ "known_variation/gene_constraint/v2", loaded_at.to_i ]) { gene_constraint.to_json }
  end

  # Each gene's constraint on its MANE Select (else canonical) transcript.
  def gene_constraint
    sql = <<~SQL
      SELECT DISTINCT ON (gene_symbol) gene_symbol,
             payload->>'lof.oe_ci.upper', payload->>'lof.pLI', payload->>'mis.z_score'
      FROM reference_evidence_records
      WHERE source = 'gnomad_constraint' AND gene_symbol IS NOT NULL
      ORDER BY gene_symbol,
               (payload->>'mane_select') = 'true' DESC,
               (payload->>'canonical') = 'true' DESC,
               id
    SQL
    genes = ActiveRecord::Base.connection.select_rows(sql).to_h do |symbol, loeuf, pli, mis_z|
      [ symbol, { loeuf: float(loeuf), pli: float(pli), mis_z: float(mis_z) } ]
    end
    {
      source: "gnomAD constraint",
      release: ReferenceDataRelease.stamp("gnomad_constraint").values.first,
      genes: genes
    }
  end

  private

  def float(value) = Float(value, exception: false)&.round(4)
end
