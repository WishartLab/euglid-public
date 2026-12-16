# Resolves each coding variant's residue position and asks whether it lands in a
# functional part of the protein (E5).
#
# Two things happen here that nothing else in the pipeline does. ANNOVAR's
# per-transcript detail — `SCN2A:NM_021007:exon15:c.G2647A:p.N883H` — is parsed
# into a residue number, which the pipeline has carried as an opaque string since
# the consequence source was written. And that residue is matched against UniProt
# features, which is the half of ACMG PM1 a catalog can answer.
#
# **Matched by gene symbol, not by transcript.** UniProt's RefSeq cross-references
# are protein accessions (NP_) and ANNOVAR reports transcripts (NM_), and nothing
# in this pipeline maps between them. So a residue from a non-canonical isoform is
# checked against canonical numbering, which is right for most genes and wrong for
# some. The criterion says so in its own text rather than leaving a reader to
# assume the coordinates were reconciled.
class ProteinFeatureRunAnnotator < RunAnnotator
  FIELDS = %w[
    protein_position protein_ref protein_alt protein_transcript protein_transcript_basis
    protein_features
  ].freeze
  BATCH_SIZE = Integer(ENV.fetch("PROTEIN_FEATURE_BATCH_SIZE", 5_000))

  # `p.N883H`, and the three-letter form ANNOVAR emits under some builds. The
  # trailing residue is optional: a frameshift is `p.L473fs` and has no
  # substituted amino acid, but it still has a position.
  PROTEIN_CHANGE = /:p\.(?<ref>[A-Z][a-z]{2}|[A-Z])(?<pos>\d+)(?<alt>[A-Z][a-z]{2}|[A-Z*])?/

  def initialize(run, batch_size: BATCH_SIZE, **options)
    super(run, **options)
    @batch_size = batch_size
  end

  def annotate!
    started = Time.current
    unless ProteinFeature.exists?
      raise PreflightError,
            "no UniProt protein features loaded, so PM1 cannot be computed for any " \
            "variant — run `rake protein_features:load` first."
    end

    retract_run_fields!(FIELDS)
    processed = 0
    positioned = 0
    matched = 0

    each_batch do |records|
      patches = {}
      records.each do |record|
        payload = record.payload
        symbol = payload["gene_symbol"].presence
        chosen = chosen_change(payload)
        next if symbol.nil? || chosen.nil?

        position = chosen[:match][:pos].to_i
        processed += 1
        positioned += 1
        features = ProteinFeature.covering(symbol, position).to_a
        matched += 1 if features.any?
        patches[record.allele_id] = {
          "protein_position" => position,
          # Three-letter, because ClinVar's index is (E4) and a join between two
          # spellings of the same change silently returns nothing.
          **residue_change(chosen[:match]),
          "protein_transcript" => chosen[:transcript],
          "protein_transcript_basis" => chosen[:basis],
          # Present-and-empty when the residue was checked and sits in no feature.
          # An absent key means the position could not be resolved at all, and PM1
          # reports the two differently.
          "protein_features" => features.map(&:to_payload)
        }
      end
      writer.merge!(patches)
    end

    publish_available_fields!(FIELDS)
    receipt(
      processed: processed, matched: matched, fields: FIELDS, started: started,
      "storage" => "postgresql:protein_features",
      "alleles_with_a_residue" => positioned,
      "features_loaded" => ProteinFeature.count,
      "genes_covered" => ProteinFeature.distinct.count(:gene_symbol),
      "release" => ReferenceDataRelease.stamp(ProteinFeatureCatalog::RELEASE_SOURCE).values.first
    )
  end

  private

  # One transcript's residue, and the same transcript's substitution. The residue
  # used to be the lowest number any transcript reported and the substitution the
  # first transcript that had one, so in a gene whose isoforms number differently
  # the two could come from different transcripts, and neither had to be the one
  # ClinVar numbers on. ClinVar names its variants on MANE Select where the gene has
  # one, and so does VEP's pick here, so MANE is taken when VEP named it and ANNOVAR
  # reported that transcript. Otherwise the lowest-numbered entry, as before, which
  # is stable across runs because the list is sorted. The basis travels with the
  # answer, so a reviewer can see which numbering PS1, PM5 and PM1 read.
  MANE_BASIS = "MANE Select".freeze
  FALLBACK_BASIS = "lowest-numbered refGene transcript".freeze

  def chosen_change(payload)
    candidates = transcript_matches(payload)
    return nil if candidates.empty?

    mane = payload["vep_mane_select"].to_s.strip
    if mane.present?
      pick = candidates.find { |c| c[:transcript] == mane } ||
             candidates.find { |c| unversioned(c[:transcript]) == unversioned(mane) }
      return pick.merge(basis: MANE_BASIS) if pick
    end

    candidates.min_by { |c| [ c[:match][:pos].to_i, c[:transcript].to_s ] }
              .merge(basis: FALLBACK_BASIS)
  end

  # The substituted residues, where the change is a substitution at all. Absent
  # for a frameshift or a change ANNOVAR spells without one — which PS1 and PM5
  # must see as "not a missense change", not as a missing lookup.
  def residue_change(match)
    return {} if match[:alt].blank?

    ref = AminoAcid.three_letter(match[:ref])
    alt = AminoAcid.three_letter(match[:alt])
    return {} if ref.nil? || alt.nil?

    { "protein_ref" => ref, "protein_alt" => alt }
  end

  # `SCN2A:NM_021007.3:exon15:c.G2647A:p.N883H`: the transcript is the second field.
  def transcript_matches(payload)
    Array(payload["transcript_consequences"]).filter_map do |entry|
      match = PROTEIN_CHANGE.match(entry.to_s)
      next if match.nil?

      { transcript: entry.to_s.split(":")[1].to_s.strip, match: match }
    end
  end

  def unversioned(transcript) = transcript.to_s.split(".").first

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
