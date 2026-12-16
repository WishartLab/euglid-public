# Records, for one genome, what the NCBI assembly and sequence reports say
# about it: assembly/annotation metadata on the `genomes` row and each
# contig's display name, UCSC name, GenBank accession, role, assembly unit and
# molecule type on `chromosomes`. The reference build writes the same fields
# for new genomes (bioservice/services/assembly_metadata.py); this is the
# path for the ~1,400 genomes built before it did, driven by
# `rake genomes:assembly_metadata`.
#
# Two small `datasets summary` calls through the bioservice, no download, no
# files. Contigs are matched by accession — RefSeq first, GenBank second, so a
# GCA-built genome resolves too — and a contig the report does not describe
# is left untouched rather than blanked.
class AssemblyMetadataLoader
  Result = Struct.new(:genome, :chromosomes_updated, :chromosomes_unmatched,
                      :annotation_release, :source_accession, :stats, keyword_init: true)

  # Chromosome columns copied from each matched sequence-report record.
  CHROMOSOME_COLUMNS = %w[name ucsc_name genbank_accession role assembly_unit molecule_type].freeze

  def initialize(genome)
    @genome = genome
  end

  def self.call(genome)
    new(genome).call
  end

  def call
    contigs = @genome.chromosomes.pluck(:chr_accession).compact
    raise ArgumentError, "genome #{@genome.accession_number} has no persisted chromosomes" if contigs.empty?

    result = BioServiceClient.post(
      "/process/assembly-metadata",
      {
        job_id: "assembly-metadata-#{SecureRandom.hex(6)}",
        accession: @genome.accession_number,
        paired_accession: @genome.paired_accession.presence,
        chromosome_accessions: contigs,
        report_progress: false
      },
      timeout: 5 * 60
    )
    raise "bioservice failed: #{result['error'].presence || 'unknown error'}" unless result["success"]

    updated = 0
    unmatched = contigs.dup
    Genome.transaction do
      # `{}` is a real answer (the report had no such block) and marks the
      # genome as fetched; only a NULL column means the backfill never ran.
      meta = result["genome"] || {}
      @genome.update!(
        assembly_stats:     meta["assembly_stats"] || {},
        assembly_info:      meta["assembly_info"] || {},
        annotation_info:    meta["annotation_info"] || {},
        annotation_release: meta["annotation_release"].presence
      )
      meta.slice("species", "genome_name", "common_name", "sequence_length", "chromosome_count",
                 "genes", "protein_coding", "non_coding", "pseudogene", "other_genes").each do |column, value|
        @genome.write_attribute(column, value)
      end
      @genome.save!

      by_accession = @genome.chromosomes.index_by(&:chr_accession)
      (result["chromosomes"] || []).each do |record|
        chromosome = by_accession[record["chr_accession"]] || by_accession[record["genbank_accession"]]
        next unless chromosome

        attrs = record.slice(*CHROMOSOME_COLUMNS).compact
        # Missing legacy lengths are metadata defects. A conflicting positive
        # length needs a rebuild; never hide it by overwriting it with NCBI's.
        attrs["sequence_length"] = record["length"] if chromosome.sequence_length.to_i.zero? && record["length"].to_i.positive?
        next if attrs.empty?

        chromosome.update!(attrs)
        unmatched.delete(chromosome.chr_accession)
        updated += 1
      end
    end

    Result.new(
      genome: @genome,
      chromosomes_updated: updated,
      chromosomes_unmatched: unmatched,
      annotation_release: @genome.annotation_release,
      source_accession: result["source_accession"],
      stats: result["stats"] || {}
    )
  end
end
