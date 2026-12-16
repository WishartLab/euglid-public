# GRCh38 contig label <-> RefSeq accession bridge. A deliberately human-specific,
# static map used by the annotated-table ingester to resolve "chr1"/"1"/"X"/"MT"
# to the RefSeq accession (NC_000001.11) that the genes table and allele_hash use.
#
# This mirrors VCFileParser.GRCH38_CHR_TO_ACCESSION. It is a temporary bridge: when
# the assembly registry (prior design Phase 0) lands, contig resolution becomes a
# per-assembly alias lookup and this module is retired. Until then, human-first
# ingest needs one authoritative label->accession source in Ruby.
module Grch38Contigs
  ASSEMBLY_ACCESSION = "GCF_000001405.40".freeze

  # rCRS, the revised Cambridge Reference Sequence. Named because chrM is special
  # in more than one place — it has no zygosity (E9), the nuclear gnomAD catalogs
  # do not cover it, and CHM13 and GRCh38 carry this exact sequence — and each of
  # those needs to recognise the contig without matching on a label.
  MITOCHONDRIAL_ACCESSION = "NC_012920.1".freeze

  LABEL_TO_ACCESSION = {
    "chr1" => "NC_000001.11", "chr2" => "NC_000002.12", "chr3" => "NC_000003.12",
    "chr4" => "NC_000004.12", "chr5" => "NC_000005.10", "chr6" => "NC_000006.12",
    "chr7" => "NC_000007.14", "chr8" => "NC_000008.11", "chr9" => "NC_000009.12",
    "chr10" => "NC_000010.11", "chr11" => "NC_000011.10", "chr12" => "NC_000012.12",
    "chr13" => "NC_000013.11", "chr14" => "NC_000014.9", "chr15" => "NC_000015.10",
    "chr16" => "NC_000016.10", "chr17" => "NC_000017.11", "chr18" => "NC_000018.10",
    "chr19" => "NC_000019.10", "chr20" => "NC_000020.11", "chr21" => "NC_000021.9",
    "chr22" => "NC_000022.11", "chrX" => "NC_000023.11", "chrY" => "NC_000024.10",
    "chrM" => MITOCHONDRIAL_ACCESSION
  }.freeze

  ACCESSION_TO_LABEL = LABEL_TO_ACCESSION.invert.freeze

  ACCESSIONS = LABEL_TO_ACCESSION.values.to_set.freeze

  # Normalize a submitted contig token to canonical "chrN" form. Accepts "chr1",
  # "1", "X", "MT"/"M"/"chrMT", and already-canonical accessions (returned as-is).
  def self.canonical_label(token)
    t = token.to_s.strip
    return ACCESSION_TO_LABEL[t] if ACCESSIONS.include?(t)          # NC_000001.11 -> chr1
    t = t.delete_prefix("chr") if t.start_with?("chr")
    t = t.upcase if %w[x y m mt].include?(t.downcase)
    t = "M" if t == "MT"
    label = "chr#{t}"
    LABEL_TO_ACCESSION.key?(label) ? label : nil
  end

  # RefSeq accession for a submitted contig token, or nil if unrecognized.
  def self.accession_for(token)
    return token if ACCESSIONS.include?(token.to_s.strip)
    label = canonical_label(token)
    label && LABEL_TO_ACCESSION[label]
  end

  def self.recognized?(token)
    !accession_for(token).nil?
  end
end
