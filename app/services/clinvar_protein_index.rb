# Builds the residue-keyed ClinVar index PS1, PM5 and PM1's hot-spot half all read
# (E4).
#
# Source is `variant_summary.txt.gz`, not the loaded `clinvar_variants` — that
# release carries no protein HGVS at all, which is the finding that made E4 a
# download rather than a join.
class ClinvarProteinIndex
  URL = "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/variant_summary.txt.gz".freeze
  RELEASE_SOURCE = "clinvar_protein".freeze

  # 1-based columns of variant_summary, by name, so a reader can check them
  # against the file's own header line.
  NAME = 2          # NM_006245.4(PPP2R5D):c.592G>A (p.Glu198Lys)
  GENE = 4
  SIGNIFICANCE = 6
  ASSEMBLY = 16
  REVIEW_STATUS = 24
  VARIATION_ID = 30

  # Every variant appears twice, once per assembly. Taking both would double every
  # count this index exists to produce.
  ASSEMBLY_WANTED = "GRCh38".freeze

  # `NM_006245.4(PPP2R5D):c.592G>A (p.Glu198Lys)` — a clean single-residue
  # substitution and nothing else. Frameshifts, in-frame indels and nonsense are
  # deliberately excluded: PS1 and PM5 are missense criteria, and `p.Leu473fs` is
  # not a residue substitution however it is spelled.
  MISSENSE = /\A(?<transcript>[NX]M_[\d.]+)?.*\(p\.(?<ref>[A-Z][a-z]{2})(?<pos>\d+)(?<alt>[A-Z][a-z]{2})\)\z/
  # Ter is a stop codon, not an amino acid — `p.Arg27Ter` is nonsense.
  STOP = "Ter".freeze

  Result = Data.define(:stored, :skipped_uncertain, :skipped_unclassified, :by_classification)

  class << self
    # `release` is what the file was published as — the date NCBI's server gave
    # it, or what the operator states — recorded in the same transaction as the
    # rows (X4), so the index and its release cannot disagree.
    def load!(io, release: nil, sha256: nil)
      rows = []
      skipped_uncertain = 0
      skipped_unclassified = 0
      now = Time.current
      seen = Set.new

      each_line(io) do |line|
        cols = line.split("\t", -1)
        next if cols.size <= VARIATION_ID
        next unless cols[ASSEMBLY] == ASSEMBLY_WANTED

        match = MISSENSE.match(cols[NAME].to_s.strip)
        next if match.nil? || match[:ref] == STOP || match[:alt] == STOP

        significance = cols[SIGNIFICANCE].to_s.strip
        classification = ClinvarProteinChange.normalize(significance)
        if classification.nil?
          significance.downcase.include?("uncertain") ? skipped_uncertain += 1
                                                      : skipped_unclassified += 1
          next
        end

        variation_id = Integer(cols[VARIATION_ID], exception: false)
        position = Integer(match[:pos])
        next if variation_id.nil?
        # One variant can appear on several RCV lines. The unique index would
        # reject the duplicate anyway; skipping here keeps the insert batches
        # honest about how many rows they carry.
        next unless seen.add?([ variation_id, position, match[:ref], match[:alt] ])

        rows << {
          gene_symbol: cols[GENE].to_s.strip.upcase, transcript: match[:transcript],
          protein_position: position, ref_aa: match[:ref], alt_aa: match[:alt],
          classification: classification, clinvar_significance: significance,
          review_stars: stars_for(cols[REVIEW_STATUS]), variation_id: variation_id,
          created_at: now, updated_at: now
        }
      end

      # Replaced wholesale. ClinVar reclassifies, and an upsert would keep
      # asserting a "Pathogenic" that has since become "Conflicting".
      ClinvarProteinChange.transaction do
        ClinvarProteinChange.delete_all
        rows.each_slice(10_000) do |slice|
          ClinvarProteinChange.insert_all(slice, unique_by: "index_clinvar_protein_changes_unique")
        end
        ReferenceDataRelease.record!(
          source: RELEASE_SOURCE, version: release, record_count: rows.size,
          sha256: sha256 || (io.is_a?(String) ? Digest::SHA256.file(io).hexdigest : "stream")
        )
      end

      Result.new(stored: ClinvarProteinChange.count, skipped_uncertain: skipped_uncertain,
                 skipped_unclassified: skipped_unclassified,
                 by_classification: ClinvarProteinChange.group(:classification).count.sort.to_h)
    end

    def stars_for(review_status)
      key = review_status.to_s.downcase.gsub(/[^a-z0-9]+/, " ").strip
      ClinvarVariant::REVIEW_STATUS_STARS[key]
    end

    private

    # Streamed, not read. variant_summary is 442 MB compressed and several GB
    # open; `readlines` on it is how a loader gets OOM-killed on a 15 GB host.
    def each_line(io)
      reader = io.is_a?(String) ? open_path(io) : io
      first = true
      reader.each_line do |line|
        if first
          first = false
          next if line.start_with?("#")
        end
        yield line.chomp
      end
    ensure
      reader.close if io.is_a?(String) && reader.respond_to?(:close)
    end

    def open_path(path)
      require "zlib"
      path.end_with?(".gz") ? Zlib::GzipReader.open(path) : File.open(path)
    end
  end
end
