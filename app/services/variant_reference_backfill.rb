# The complete genomes that still need an other-eukaryote variant bundle, for
# `rake variants:references:add_all`: every complete non-human genome without a
# ready or in-flight bundle.
#
# Genomes visitors asked for while the request button existed come first (most
# asked first), then the rest smallest first, so most genomes open for VCF
# annotation early and the largest builds, which need the most memory on the
# pipeline host, come last. EVA's catalogue is asked for everywhere: the import
# says "not attached" where EVA publishes nothing for the paired GenBank assembly.
class VariantReferenceBackfill
  HUMAN_TAXON = 9606
  # GRCh38 and T2T-CHM13; human VCFs take the human workbench, and the
  # bioservice refuses a human bundle anyway.
  HUMAN_ACCESSIONS = [ Grch38Contigs::ASSEMBLY_ACCESSION, "GCF_009914755.1" ].freeze
  IN_FLIGHT = %w[preparing building].freeze

  Candidate = Struct.new(:accession, :known_variants, :sequence_length, :name, :requests, keyword_init: true)

  # retry_failed: include genomes whose latest bundle failed. only: accessions.
  # min_bp/max_bp: bounds on the genome's sequence length.
  def self.candidates(eva: true, retry_failed: false, only: [], min_bp: nil, max_bp: nil)
    genomes = Genome.where(status: "complete")
    genomes = genomes.where(accession_number: only) if only.any?
    rows = genomes.pluck(:id, :accession_number, :organism_id, :sequence_length, :genome_name)
    ids = rows.map(&:first)
    bundles = VariantReferenceBundle.where(genome_id: ids).order(:id).pluck(:genome_id, :status, :digest)
                                    .group_by(&:first)
    requests = VariantReferenceRequest.where(genome_id: ids).pluck(:genome_id, :request_count).to_h

    rows.filter_map do |id, accession, organism_id, length, name|
      next if human?(organism_id, accession, name)
      next unless needs_bundle?(bundles.fetch(id, []), retry_failed: retry_failed)

      bp = length.to_s[/\A\d+\z/]&.to_i
      next if min_bp && (bp.nil? || bp < min_bp)
      next if max_bp && (bp.nil? || bp > max_bp)

      Candidate.new(accession: accession, known_variants: eva ? "eva" : nil, sequence_length: bp, name: name,
                    requests: requests.fetch(id, 0))
    end.sort_by { |c| [ -c.requests, c.sequence_length || Float::INFINITY, c.accession ] }
  end

  # Human genomes take the human workbench, never a bundle. Also the rule
  # variants:references:tool_plan uses to leave them out.
  def self.human?(organism_id, accession, name)
    organism_id.to_i == HUMAN_TAXON || HUMAN_ACCESSIONS.include?(accession) || name.to_s.start_with?("Homo sapiens")
  end

  # [genome_id, status, digest] rows, oldest first.
  def self.needs_bundle?(rows, retry_failed:)
    return true if rows.empty?
    return false if rows.any? { |_, status, digest| status == "ready" && digest.present? }
    return false if rows.any? { |_, status, _| IN_FLIGHT.include?(status) }

    # A retired bundle was an administrator's decision; `add ASSEMBLY= REBUILD=1`
    # overrides it for one genome.
    case rows.last[1]
    when "failed" then retry_failed
    when "retired" then false
    else true
    end
  end
  private_class_method :needs_bundle?
end
