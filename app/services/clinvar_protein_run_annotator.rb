# What ClinVar knows about the residue this variant changes (E4).
#
# Three criteria read it and they ask three different questions of the same
# lookup: PS1 wants the same amino acid change already called pathogenic, PM5
# wants a *different* pathogenic change at the residue, and PM1's hot-spot half
# wants pathogenic density with no benign variation.
#
# Runs after ProteinFeatureRunAnnotator, whose parse of ANNOVAR's per-transcript
# detail supplies the residue and the substituted amino acids in ClinVar's own
# three-letter spelling.
class ClinvarProteinRunAnnotator < RunAnnotator
  FIELDS = %w[clinvar_residue].freeze
  BATCH_SIZE = Integer(ENV.fetch("CLINVAR_PROTEIN_BATCH_SIZE", 5_000))

  def initialize(run, batch_size: BATCH_SIZE, **options)
    super(run, **options)
    @batch_size = batch_size
  end

  def annotate!
    started = Time.current
    unless ClinvarProteinChange.exists?
      raise PreflightError,
            "no ClinVar protein index loaded, so PS1 and PM5 cannot be computed for " \
            "any variant — run `rake clinvar_protein:load` first."
    end

    retract_run_fields!(FIELDS)
    processed = 0
    matched = 0

    each_batch do |records|
      patches = {}
      records.each do |record|
        payload = record.payload
        symbol = payload["gene_symbol"].presence
        position = payload["protein_position"]
        next if symbol.nil? || position.nil?

        processed += 1
        residue = residue_evidence(symbol, position, payload)
        matched += 1 if residue["at_residue"].positive?
        patches[record.allele_id] = { "clinvar_residue" => residue }
      end
      writer.merge!(patches)
    end

    publish_available_fields!(FIELDS)
    receipt(
      processed: processed, matched: matched, fields: FIELDS, started: started,
      "storage" => "postgresql:clinvar_protein_changes",
      "indexed_changes" => ClinvarProteinChange.count,
      "genes_indexed" => ClinvarProteinChange.distinct.count(:gene_symbol),
      "release" => ReferenceDataRelease.stamp(ClinvarProteinIndex::RELEASE_SOURCE).values.first
    )
  end

  private

  # ACMG's "mutational hot spot" is a *region*, not a residue — measured on the
  # NeWGS paper's own cases, a per-residue reading fires on none of the two the
  # curators assigned PM1 to, because neither published variant is itself in
  # ClinVar. PPP2R5D p.Glu198Lys has nothing at residue 198 and six pathogenic
  # changes within five residues of it.
  #
  # So the window is fetched once and both readings are derived from it, rather
  # than issuing a second query per allele.
  WINDOW = Integer(ENV.fetch("CLINVAR_HOTSPOT_WINDOW", 5))

  def residue_evidence(symbol, position, payload)
    nearby = ClinvarProteinChange
             .where(gene_symbol: symbol.to_s.upcase,
                    protein_position: (position - WINDOW)..(position + WINDOW)).to_a
    rows = nearby.select { |r| r.protein_position == position }
    ref = payload["protein_ref"]
    alt = payload["protein_alt"]

    # The allele's own ClinVar record, where it has one. Excluded from "the same
    # change is known pathogenic", because PS1 is about a *different* variant
    # producing the same amino acid change — if it is the same variation, the
    # evidence is ClinVar's own classification of this allele, which PP5 already
    # reads. Counting it here would assert two criteria from one fact.
    own = payload["clinvar_variation_id"]
    same, other = rows.partition { |r| r.ref_aa == ref && r.alt_aa == alt }
    same = same.reject { |r| own.present? && r.variation_id.to_s == own.to_s }

    {
      "at_residue" => rows.size,
      "pathogenic_at_residue" => rows.count(&:pathogenic_side?),
      "benign_at_residue" => rows.count(&:benign_side?),
      "conflicting_at_residue" => rows.count { |r| r.classification == ClinvarProteinChange::CONFLICTING },
      # The regional reading PM1's hot-spot half uses.
      "window" => WINDOW,
      "pathogenic_in_window" => nearby.count(&:pathogenic_side?),
      "benign_in_window" => nearby.count(&:benign_side?),
      # PS1's evidence: the same substitution, from another variation.
      "same_change" => same.map(&:to_payload),
      # PM5's evidence: a different substitution at the same residue.
      "other_changes" => other.map(&:to_payload),
      # Whether the residue number came from the same transcript ClinVar used. A
      # mismatch does not invalidate the lookup — most transcripts of a gene share
      # numbering — but it is the thing a reviewer should check first when a
      # result looks wrong, so it travels with the answer.
      "transcript_agrees" => transcript_agrees?(rows, payload)
    }
  end

  # Asked of the transcript the residue was numbered on, which ProteinFeatureRunAnnotator
  # records. Asking whether *any* of our transcripts appeared among ClinVar's answered
  # yes for a residue taken from a different isoform, which is the case the flag is
  # for. Runs annotated before that field existed fall back to the old question.
  def transcript_agrees?(rows, payload)
    theirs = rows.filter_map(&:transcript).map { |t| t.split(".").first }.uniq
    return nil if theirs.empty?

    numbered_on = payload["protein_transcript"].to_s.split(".").first
    return theirs.include?(numbered_on) if numbered_on.present?

    ours = Array(payload["transcript_consequences"])
           .filter_map { |e| e.to_s.split(":")[1]&.split(".")&.first }
    return nil if ours.empty?

    theirs.intersect?(ours)
  end

  def each_batch
    last_id = 0

    loop do
      records = enrichment_scope(
        AlleleAnnotation
          .select("allele_annotations.allele_id, allele_annotations.payload")
          .joins("JOIN run_variants ON run_variants.allele_id = allele_annotations.allele_id " \
                 "AND run_variants.analysis_run_id = allele_annotations.analysis_run_id")
          .where(analysis_run_id: run.id, source_key: AlleleAnnotation::NATIVE_SOURCE)
      ).where("allele_annotations.allele_id > ?", last_id)
       .order(:allele_id)
       .limit(@batch_size)
       .to_a
      break if records.empty?

      yield records
      last_id = records.last.allele_id
      break if records.size < @batch_size
    end
  end
end
