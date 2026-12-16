# Registry operations stay in Rails; package download and inspection run in the
# bioservice, through VariantReferencePrepareJob's existing bulk queue.
class VariantReferenceImporter
  # `known_variants: "eva"` asks the import to attach EVA's catalogue (C6).
  def self.register(accession, rebuild: false, known_variants: nil)
    unless accession.match?(/\AGC[AF]_\d{9}\.\d+\z/)
      raise ArgumentError, "Use an exact versioned assembly accession: #{accession}"
    end

    genome = Genome.find_by(accession_number: accession) ||
      Genome.create_or_find_by!(accession_number: accession)
    genome.with_lock do
      latest = genome.variant_reference_bundles.order(id: :desc).first
      # Never enqueue the same in-flight build twice, even with REBUILD=1.
      if latest && %w[preparing building].include?(latest.status)
        return [ latest, false ]
      end
      if latest && !rebuild
        return [ latest, false ] unless latest.status == "failed" && latest.digest.blank?

        latest.update!(status: "preparing", error_message: nil)
        return [ latest, true ]
      end

      bundle = genome.variant_reference_bundles.create!(assembly_accession: accession,
        annotation_release: "Awaiting NCBI package",
        preparation: { source: "ncbi", known_variants: known_variants }.compact)
      [ bundle, true ]
    end
  end
end
