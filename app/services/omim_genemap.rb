# OMIM's genemap2.txt: one row per mapped gene or locus, with every phenotype
# OMIM links to it nested in a single column. ReferenceKnowledgeLoader stores one
# `omim` evidence record per gene and phenotype, and GeneEvidenceRunAnnotator
# copies them into a run as `omim_phenotypes`.
#
# morbidmap.txt is not read. It is the same phenotype column turned inside out (on
# the 2026-12-14 release, 9,005 phenotype entries over 6,312 gene MIMs in both
# files), and genemap2 also carries the HGNC symbol and Entrez id a variant's gene
# is matched on.
#
# **Licensed data.** OMIM's files come with an academic download key, and the
# copyright line at the top of each file points to https://omim.org/help/agreement.
# Nothing here is committed: the files live under the knowledge root
# (`rake annotations:fetch_omim`), and the source is optional, so a host without
# the licence runs every stage as before.
module OmimGenemap
  SOURCE = "omim".freeze
  ENTRY_URL = "https://omim.org/entry/%s".freeze

  # The columns this reads, by the header OMIM writes. A file whose header lacks
  # one is refused rather than loaded with a gap.
  COLUMNS = {
    mim: "MIM Number", symbol: "Approved Gene Symbol", entrez: "Entrez Gene ID",
    phenotypes: "Phenotypes", cyto: "Cyto Location"
  }.freeze

  # OMIM's own parser (github.com/OMIM-org/genemap2-parser) reads each phenotype
  # with these two patterns: the first when the phenotype has its own MIM number,
  # the second when it shares the gene's. The inheritance list follows the mapping
  # key, comma-separated.
  WITH_MIM = /\A(.*),\s(\d{6})\s\((\d)\)(?:,\s*(.*))?\z/
  SAME_MIM = /\A(.*)\((\d)\)(?:,\s*(.*))?\z/

  # The phenotype mapping key, as genemap2's own footer explains it.
  MAPPING_KEYS = {
    1 => "association, defect unknown",
    2 => "linkage only",
    3 => "molecular basis known",
    4 => "contiguous gene syndrome"
  }.freeze

  # One phenotype under one gene. The qualifiers are OMIM FAQ 1.6: `[ ]` marks a
  # "nondisease" (mostly a lab-value variation), `{ }` a susceptibility to a
  # multifactorial disorder or to infection, and a leading `?` a provisional
  # gene-phenotype relationship.
  Phenotype = Data.define(:name, :mim, :mapping_key, :inheritance,
                          :provisional, :susceptibility, :non_disease) do
    # A relationship OMIM states without reservation: the molecular basis is
    # known (or it is a contiguous-gene syndrome), and the entry carries none of
    # the three qualifiers. Only these feed the gene's mode of inheritance.
    def confirmed?
      [ 3, 4 ].include?(mapping_key) && !provisional && !susceptibility && !non_disease
    end

    # The one word a reviewer needs first. The qualifiers outrank the mapping key:
    # a provisional link with a known molecular basis is still provisional.
    def status
      return "non-disease" if non_disease
      return "susceptibility" if susceptibility
      return "provisional" if provisional

      MAPPING_KEYS.fetch(mapping_key, "mapping key #{mapping_key}")
    end

    def disease_id = "OMIM:#{mim}"
  end

  module_function

  def phenotypes(field, gene_mim)
    field.to_s.split(";").filter_map { |text| phenotype(text.strip, gene_mim) }
  end

  def phenotype(text, gene_mim)
    return nil if text.empty?

    if (match = WITH_MIM.match(text))
      raw, mim, key, inheritance = match.captures
    elsif (match = SAME_MIM.match(text))
      raw, key, inheritance = match.captures
      mim = gene_mim
    else
      return nil
    end

    raw = raw.strip
    non_disease = raw.start_with?("[")
    susceptibility = raw.start_with?("{")
    unwrapped = raw.sub(/\A[\[{]/, "").sub(/[\]}]\z/, "")
    provisional = unwrapped.start_with?("?")
    Phenotype.new(
      name: unwrapped.delete_prefix("?").strip, mim: mim.to_s, mapping_key: key.to_i,
      inheritance: inheritance.to_s.split(",").map(&:strip).reject(&:empty?),
      provisional: provisional, susceptibility: susceptibility, non_disease: non_disease
    )
  end

  # How many phenotype entries a genemap2 file holds, for a fetch to report.
  def phenotypes_in(path)
    File.foreach(path).sum do |line|
      next 0 if line.start_with?("#")

      columns = line.chomp.split("\t", -1)
      columns.size > 12 ? phenotypes(columns[12], columns[5]).size : 0
    end
  end

  # The compact form written into a run's payload, one per phenotype. `gene` is
  # kept because a copy-number call lists the phenotypes of every gene it spans.
  def entry(record)
    payload = record.payload || {}
    {
      "gene" => record.gene_symbol,
      "id" => "OMIM:#{payload['phenotype_mim']}",
      "name" => payload["phenotype"],
      "status" => record.classification,
      "mapping_key" => payload["mapping_key"],
      "inheritance" => payload["inheritance"].presence,
      "gene_mim" => payload["gene_mim"] && "OMIM:#{payload['gene_mim']}"
    }.compact
  end
end
