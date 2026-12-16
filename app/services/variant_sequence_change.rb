# What one variant does to the DNA and to the protein, for the evidence panel's
# sequence view (docs/VARIANT_PIPELINE.md, "The sequence view"): the reference
# and altered bases with 20 either side, read in the gene's direction, and the
# reference and altered protein around the change, with the UniProt features the
# change reaches.
#
# Nothing here translates anything. The bases come from the GRCh38 FASTA
# (ReadReference). The codons, residues and positions are VEP's, from the run's
# annotation (variants/sources/vep.py), and so is a frameshift's new reading
# frame (VEP's Downstream plugin). The reference protein is the stored RefSeq
# protein the structure card uses. This side only lines those up, and refuses,
# with a reason, wherever they do not agree:
#
# * the protein is drawn only when the stored protein is VEP's transcript or its
#   MANE Select pair, and has VEP's reference residues at VEP's position;
# * a frameshift's protein is drawn only when the rebuilt protein's length
#   matches the length change Downstream reported.
class VariantSequenceChange
  FLANK = 20
  # Bases of the changed span drawn; a longer change is counted, not drawn.
  MAX_DRAWN = 200
  FEATURE_LIMIT = 100
  # An upload asks VEP only about alleles under 1% in gnomAD (RARE_BELOW in
  # bioservice/variants/annotate.py), so a common one has no VEP columns at all.
  RARE_BELOW = 0.01
  BUILD = "GRCh38".freeze
  COMPLEMENT = { "A" => "T", "C" => "G", "G" => "C", "T" => "A", "N" => "N" }.freeze
  HGVSP = /p\.\(?(?<ref>[A-Z][a-z]{2})(?<pos>\d+)(?<alt>[A-Z][a-z]{2})/

  def self.for(run, allele_id) = new(run, allele_id).call

  def initialize(run, allele_id)
    @run = run
    @allele_id = allele_id.to_i
  end

  # nil when the allele is not one of the run's variants.
  def call
    allele = Allele.joins(:run_variants).find_by(id: @allele_id, run_variants: { analysis_run_id: @run.id })
    return nil unless allele

    @allele = allele
    @annotation = RunPayloads.fetch(@run, [ allele.id ])[allele.id] || {}
    protein = protein_json
    { variant: variant_json, dna: dna_json, protein: protein, features: features_json(protein) }
  end

  # --- pure helpers, public for the specs -------------------------------------

  # The changed part of a VCF allele pair: the shared leading bases (VCF's anchor
  # base and any more) and shared trailing bases removed. `offset` is how many
  # leading bases were shared, so the change starts at `pos + offset`.
  def self.trim(ref, alt)
    ref = ref.to_s.upcase
    alt = alt.to_s.upcase
    prefix = 0
    prefix += 1 while prefix < ref.length && prefix < alt.length && ref[prefix] == alt[prefix]
    ref_rest = ref[prefix..].to_s
    alt_rest = alt[prefix..].to_s
    suffix = 0
    suffix += 1 while suffix < ref_rest.length && suffix < alt_rest.length && ref_rest[-1 - suffix] == alt_rest[-1 - suffix]
    { offset: prefix, ref: ref_rest[0, ref_rest.length - suffix].to_s, alt: alt_rest[0, alt_rest.length - suffix].to_s }
  end

  def self.reverse_complement(bases) = bases.to_s.upcase.reverse.chars.map { |b| COMPLEMENT.fetch(b, "N") }.join

  # The altered protein, built from VEP's description of the change, or nil when
  # that description cannot be laid on `reference` (which carries its final "*").
  #
  # frameshift: everything before the first changed residue (HGVSp), that
  # residue, then Downstream's new frame from the residue after it. Downstream
  # starts its frame at the codon the change first touches, `cds_start` rounded
  # down to a codon boundary, which can be one residue before HGVSp's.
  def self.altered_protein(reference:, start:, ref_aa:, alt_aa:, frameshift: false,
                           hgvsp: nil, cds_start: nil, downstream: nil, length_change: nil)
    if frameshift
      match = HGVSP.match(hgvsp.to_s)
      return nil unless match && cds_start && !downstream.nil? && !length_change.nil?

      first = match[:pos].to_i
      alt_first = AminoAcid.one_letter(match[:alt])
      return nil if alt_first.nil? || first < 1 || first > reference.length

      altered = if alt_first == "*"
        "#{reference[0, first - 1]}*"
      else
        frame_start = (cds_start - (cds_start % 3)) / 3 + 1
        offset = first + 1 - frame_start
        return nil if offset.negative?
        return nil if offset >= 1 && downstream[offset - 1] != alt_first

        "#{reference[0, first - 1]}#{alt_first}#{downstream[offset..]}*"
      end
      return nil unless altered.length - 1 - (reference.length - 1) == length_change

      return altered
    end

    ref_core = ref_aa == "-" ? "" : ref_aa.to_s
    alt_core = alt_aa == "-" ? "" : alt_aa.to_s
    return nil if alt_core.include?("X") || ref_core.include?("X")

    altered = if ref_core.empty?
      # An insertion after residue `start` (VEP's "34-35").
      "#{reference[0, start]}#{alt_core}#{reference[start..]}"
    else
      return nil unless reference[start - 1, ref_core.length] == ref_core

      "#{reference[0, start - 1]}#{alt_core}#{reference[(start - 1 + ref_core.length)..]}"
    end
    stop_at = altered.index("*")
    stop_at ? altered[0..stop_at] : altered
  end

  # The residues to mark, 1-based and inclusive, in each protein. A span whose
  # end is before its start is a point between residues: an insertion's place
  # in the reference, a deletion's in the altered protein. A truncation (a
  # frameshift, or a gained stop) marks everything from the first changed
  # residue to the reference's end, and the altered protein's new frame or stop.
  def self.changed_spans(reference, altered, frameshift_first: nil, truncating: false)
    return [ [ frameshift_first, reference.length - 1 ], [ frameshift_first, altered.length ] ] if frameshift_first
    return [ nil, nil ] if reference == altered

    prefix = 0
    prefix += 1 while prefix < reference.length && prefix < altered.length && reference[prefix] == altered[prefix]
    return [ [ prefix + 1, reference.length - 1 ], [ prefix + 1, altered.length ] ] if truncating

    suffix = 0
    suffix += 1 while suffix < reference.length - prefix && suffix < altered.length - prefix &&
                      reference[-1 - suffix] == altered[-1 - suffix]
    [ [ prefix + 1, reference.length - suffix ], [ prefix + 1, altered.length - suffix ] ]
  end

  private

  def variant_json
    {
      chrom: @allele.chrom_label.presence || @allele.chromosome_accession,
      pos: @allele.pos, ref: @allele.ref, alt: @allele.alt,
      gene: value("vep_symbol") || value("gene_symbol"),
      consequence: value("vep_consequence"),
      hgvsc: value("vep_hgvsc"), hgvsp: value("vep_hgvsp"),
      transcript: value("vep_transcript"), mane_select: value("vep_mane_select"),
      exon: value("vep_exon"), cdna_position: value("vep_cdna_position"),
      cds_position: value("vep_cds_position"), codons: value("vep_codons")
    }
  end

  # --- DNA -------------------------------------------------------------------

  def dna_json
    ref = @allele.ref.to_s.upcase
    alt = @allele.alt.to_s.upcase
    unless [ ref, alt ].all? { |a| a.match?(/\A[ACGTN]+\z/) }
      return { status: "not_shown",
               reason: "This allele is written symbolically (#{@allele.alt}), so there are no bases to draw." }
    end

    change = self.class.trim(ref, alt)
    start = @allele.pos + change[:offset]
    stop = start + change[:ref].length - 1
    before = bases([ start - FLANK, 1 ].max, start - 1)
    after = bases(stop + 1, stop + FLANK)
    drawn = change[:ref].length <= MAX_DRAWN && change[:alt].length <= MAX_DRAWN
    if drawn && change[:ref].present?
      genome = bases(start, stop)
      unless genome == change[:ref]
        return { status: "mismatch",
                 reason: "GRCh38 has #{genome.presence || 'nothing'} at #{start}-#{stop}, not the #{change[:ref]} this allele names." }
      end
    end

    strand = @annotation["vep_strand"].to_i == -1 ? -1 : 1
    ref_change = change[:ref]
    alt_change = change[:alt]
    if strand == -1
      before, after = self.class.reverse_complement(after), self.class.reverse_complement(before)
      ref_change = self.class.reverse_complement(ref_change)
      alt_change = self.class.reverse_complement(alt_change)
    end

    {
      status: "shown",
      # "gene" when VEP named the transcript's strand, else the genome's + strand.
      orientation: @annotation.key?("vep_strand") ? "gene" : "genome",
      strand: strand == -1 ? "-" : "+",
      start: start, stop: stop, flank: FLANK,
      before: before, after: after,
      ref: drawn ? ref_change : nil, alt: drawn ? alt_change : nil,
      ref_length: change[:ref].length, alt_length: change[:alt].length
    }
  rescue ReadReference::Unavailable, ArgumentError => e
    { status: "not_shown", reason: "The GRCh38 reference could not be read here: #{e.message}" }
  end

  def bases(from, to)
    return "" if to < from

    ReadReference.bases(build: BUILD, contig: @allele.chromosome_accession, start: from, stop: to)
  end

  # --- protein ---------------------------------------------------------------

  def protein_json
    # VEP writes a strand for every variant it places on a transcript, and runs
    # annotated before the sequence columns have none.
    unless @annotation.key?("vep_strand") || @annotation.key?("vep_amino_acids")
      return nil unless coding_consequence?

      return { status: "not_annotated", reason: not_annotated_reason }
    end

    span = positions(value("vep_protein_position"))
    amino_acids = value("vep_amino_acids")
    return nil if span.nil? || amino_acids.nil?

    ref_aa, alt_aa = amino_acids.include?("/") ? amino_acids.split("/", 2) : [ amino_acids, amino_acids ]
    base = {
      hgvsp: value("vep_hgvsp"), amino_acids: amino_acids, start: span.first, stop: span.last,
      consequence: value("vep_consequence"), nmd_escape: @annotation["vep_nmd_escape"],
      length_change: @annotation["vep_protein_length_change"], domains: Array(@annotation["vep_domains"])
    }

    gene, refusal = protein_gene
    return base.merge(status: "no_protein", reason: refusal) unless gene

    reference = "#{gene.protein_sequence.to_s.upcase.gsub(/\s/, '').delete_suffix('*')}*"
    base = base.merge(accession: gene.protein_accession, transcript: gene.transcript_accession,
                      symbol: gene.symbol, ref_length: reference.length - 1)

    if consequences.include?("start_lost")
      return base.merge(status: "not_built", reference: reference,
                        reason: "The start codon is lost; where translation begins instead is not predicted.")
    end

    ref_core = ref_aa == "-" ? "" : ref_aa
    unless ref_core.empty? || reference[span.first - 1, ref_core.length] == ref_core
      return base.merge(status: "mismatch",
                        reason: "VEP's reference residues #{ref_core} at #{span.first} are not the stored " \
                                "#{gene.protein_accession || gene.symbol} protein's there.")
    end

    frameshift = consequences.include?("frameshift_variant")
    altered = self.class.altered_protein(
      reference: reference, start: span.first, ref_aa: ref_aa, alt_aa: alt_aa,
      frameshift: frameshift, hgvsp: value("vep_hgvsp"), cds_start: positions(value("vep_cds_position"))&.first,
      downstream: @annotation["vep_downstream_protein"], length_change: @annotation["vep_protein_length_change"]
    )
    unless altered
      reason = if frameshift && !@annotation.key?("vep_protein_length_change")
        "The new reading frame was not translated for this run (VEP's Downstream plugin did not run)."
      else
        "VEP's description of the change could not be laid on the stored protein."
      end
      return base.merge(status: "not_built", reference: reference, reason: reason)
    end

    first = frameshift ? HGVSP.match(value("vep_hgvsp").to_s)[:pos].to_i : nil
    truncating = frameshift || consequences.include?("stop_gained")
    ref_changed, alt_changed = self.class.changed_spans(reference, altered, frameshift_first: first,
                                                                            truncating: truncating)
    base.merge(
      status: "shown", reference: reference, altered: altered,
      alt_length: (altered.index("*") || altered.length),
      truncating: truncating,
      stop_lost: consequences.include?("stop_lost"),
      ref_changed: ref_changed, alt_changed: alt_changed
    )
  end

  # The stored protein, when it is the protein VEP described: the gene row's
  # transcript is VEP's own or its MANE Select pair (the RefSeq NM_ of an
  # Ensembl ENST, and the other way round).
  def protein_gene
    symbols = [ value("vep_symbol"), *value("gene_symbol").to_s.split(/[;,]/) ].compact.map(&:strip).reject(&:blank?).uniq
    return [ nil, "No gene is named for this variant." ] if symbols.empty?

    genes = Gene.where(symbol: symbols, chromosome_accession: @allele.chromosome_accession)
                .where.not(protein_sequence: [ nil, "" ]).order(:id).to_a
    return [ nil, "No stored protein for #{symbols.first} on GRCh38." ] if genes.empty?

    wanted = [ value("vep_transcript"), value("vep_mane_select") ].compact.map { |t| unversioned(t) }
    gene = genes.find { |g| wanted.include?(unversioned(g.transcript_accession)) }
    return [ gene, nil ] if gene

    stored = genes.first
    [ nil, "VEP described #{value('vep_transcript') || 'another transcript'}, but the stored #{stored.symbol} protein is " \
           "#{stored.protein_accession || 'from'} #{stored.transcript_accession}; drawing one on the other would " \
           "misplace the change." ]
  end

  # --- features ----------------------------------------------------------------

  # The UniProt features the change reaches: those it overlaps and, when the
  # protein is cut short, those after the cut ("lost") or across it ("cut").
  def features_json(protein)
    return nil unless protein && protein[:status] == "shown" && protein[:ref_changed]

    first, last = protein[:ref_changed]
    truncated = protein[:truncating]
    rows = ProteinFeature.where(gene_symbol: protein[:symbol]).order(:start_pos, :end_pos, :id).to_a
    reached = rows.filter_map do |feature|
      if truncated
        next if feature.end_pos < first

        effect = feature.start_pos >= first ? "lost" : "cut"
      else
        next if feature.end_pos < first || feature.start_pos > [ last, first ].max

        effect = "at the change"
      end
      feature.to_payload.slice("type", "name", "start", "end", "describe").merge("effect" => effect)
    end

    uniprot_length = rows.filter_map(&:protein_length).first
    {
      source: "UniProt",
      count: reached.length,
      items: reached.first(FEATURE_LIMIT),
      numbering_note: (if uniprot_length && uniprot_length != protein[:ref_length]
                         "UniProt's protein is #{uniprot_length} residues and the stored one #{protein[:ref_length]}, " \
                           "so feature positions may not line up exactly."
                       end)
    }
  end

  # Why a coding change has no codon or residue to draw. Only the first case is
  # mended by re-annotating: a common allele is never sent to VEP, and an allele
  # VEP did not place on a transcript stays unplaced.
  def not_annotated_reason
    if @annotation.keys.any? { |key| key.start_with?("vep_") }
      "This run's annotation predates VEP's codon and residue columns; re-annotating the run adds them."
    elsif common_in_gnomad?
      "VEP is asked only about alleles under 1% in gnomAD, and this one is more common, so no codon " \
        "or residue was recorded for it. Its consequence is ANNOVAR's."
    else
      "VEP did not place this allele on a transcript, so no codon or residue was recorded for it. " \
        "Its consequence is ANNOVAR's."
    end
  end

  # As the service decides rarity: the larger of the two gnomAD frequencies.
  def common_in_gnomad?
    found = %w[gnomad_exome_all gnomad_genome_all].filter_map { |key| @annotation[key]&.to_f }
    found.any? && found.max >= RARE_BELOW
  end

  # --- small -------------------------------------------------------------------

  def value(key)
    raw = @annotation[key]
    raw.is_a?(String) ? raw.strip.presence : raw
  end

  def consequences = value("vep_consequence").to_s.split(/[,&]/).map(&:strip)

  CODING = %w[missense_variant synonymous_variant stop_gained stop_lost start_lost frameshift_variant
              inframe_insertion inframe_deletion protein_altering_variant].freeze

  def coding_consequence?
    (consequences & CODING).any? || @annotation["effect"].to_s.match?(/SNV|frameshift|stop|nonframeshift/)
  end

  # "1188-1189" → [1188, 1189]; "553" → [553, 553]; "?-12" and "-" → nil.
  def positions(raw)
    first, last = raw.to_s.split("-", 2)
    return nil unless first.to_s.match?(/\A\d+\z/)
    return [ first.to_i, first.to_i ] if last.nil?
    return nil unless last.match?(/\A\d+\z/)

    [ first.to_i, last.to_i ]
  end

  def unversioned(accession) = accession.to_s.split(".").first
end
