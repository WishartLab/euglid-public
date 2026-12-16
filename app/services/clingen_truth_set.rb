# The ClinGen Evidence Repository's expert-panel classifications as a truth set
# for the ACMG suggester (X2).
#
# The export (`erepo.clinicalgenome.org/evrepo/api/classifications/all?format=tabbed`)
# holds one row per curation: the variant's HGVS on every sequence it has been
# described on, the panel's class, and the criteria it applied and considered.
# That last column is what makes it worth more than ClinVar's three-star records:
# the suggester can be compared criterion by criterion, not only by class.
#
# This writes a single-sample GRCh38 VCF of the curated variants (one record per
# allele, genotype 0/1, the curation's ClinGen allele id in INFO/CAID) and a
# JSON-lines file of the curations, keyed by that id. The VCF goes through the
# ordinary pipeline; the id survives normalization in `run_variants.extra`, so
# AcmgConcordance can join each suggestion to its curation without guessing.
class ClingenTruthSet
  COLUMNS = {
    hgvs: "HGVS Expressions", gene: "HGNC Gene Symbol", assertion: "Assertion",
    met: "Applied Evidence Codes (Met)", not_met: "Applied Evidence Codes (Not Met)",
    panel: "Expert Panel", caid: "Allele Registry Id", variation_id: "ClinVar Variation Id",
    disease: "Disease", mondo: "Mondo Id", approved: "Approval Date", retracted: "Retracted"
  }.freeze

  ASSERTIONS = {
    "Pathogenic" => "pathogenic", "Likely Pathogenic" => "likely_pathogenic",
    "Uncertain Significance" => "uncertain_significance",
    "Likely Benign" => "likely_benign", "Benign" => "benign"
  }.freeze

  # NC_000017.11:g.43045712del, on a GRCh38 chromosome accession.
  GENOMIC = /\A(NC_\d{6}\.\d+):g\.(\d+)(?:_(\d+))?(.*)\z/

  MAX_SPAN = 1_000

  Result = Data.define(:records, :curations, :skipped)

  def initialize(fasta_path)
    @fasta = FastaReader.new(fasta_path)
  end

  def build(tsv_path, vcf_path, curations_path)
    skipped = Hash.new(0)
    by_allele = {}
    curations = 0
    File.open(curations_path, "w") do |out|
      each_row(tsv_path) do |row|
        next skipped["retracted"] += 1 if row[:retracted].to_s.casecmp?("true")

        assertion = ASSERTIONS[row[:assertion].to_s.strip]
        next skipped["unknown assertion"] += 1 if assertion.nil?

        allele = vcf_allele(row[:hgvs])
        next skipped[allele] += 1 if allele.is_a?(String)

        # ClinGen writes "-" where a curation has no allele id.
        caid = row[:caid].to_s.strip.then { |id| id.presence && id != "-" ? id : nil } || allele.values.join(":")
        by_allele[allele] ||= caid
        out.puts(JSON.generate({
          "caid" => by_allele[allele], "assertion" => assertion,
          "met" => codes(row[:met]), "not_met" => codes(row[:not_met]),
          "gene" => row[:gene].presence, "panel" => row[:panel].presence,
          "disease" => row[:disease].presence, "mondo" => row[:mondo].presence,
          "clinvar_variation_id" => row[:variation_id].presence, "approved" => row[:approved].presence
        }))
        curations += 1
      end
    end
    write_vcf(vcf_path, by_allele)
    Result.new(records: by_allele.size, curations: curations, skipped: skipped)
  end

  # "PVS1, PM2_Supporting, PP4_Moderate" -> [["PVS1", "very_strong"], ...]
  STRENGTHS = { "verystrong" => "very_strong", "strong" => "strong", "moderate" => "moderate",
                "supporting" => "supporting", "standalone" => "very_strong", "stand alone" => "very_strong" }.freeze
  LETTER = { "PVS" => "very_strong", "PS" => "strong", "PM" => "moderate", "PP" => "supporting",
             "BA" => "very_strong", "BS" => "strong", "BP" => "supporting" }.freeze

  def self.parse_code(token)
    code, suffix = token.to_s.strip.split("_", 2)
    letters = code.to_s[/\A(PVS|PS|PM|PP|BA|BS|BP)\d\z/, 1]
    return nil unless letters

    strength = suffix ? STRENGTHS[suffix.downcase.delete(" -")] || STRENGTHS[suffix.downcase] : LETTER[letters]
    [ code, strength || LETTER[letters] ]
  end

  private

  def codes(field)
    field.to_s.split(",").filter_map { |token| self.class.parse_code(token) }
  end

  def each_row(path)
    header = nil
    File.foreach(path) do |line|
      fields = line.chomp.split("\t", -1)
      if header.nil?
        header = fields.map { |name| name.delete_prefix("#") }
        next
      end
      raw = header.zip(fields).to_h
      yield COLUMNS.transform_values { |name| raw[name] }
    end
  end

  # The allele as VCF (chrom, pos, ref, alt), or a reason it is left out.
  def vcf_allele(expressions)
    expression = expressions.to_s.split(",").map(&:strip)
                            .find { |e| (m = GENOMIC.match(e)) && Grch38Contigs::ACCESSION_TO_LABEL.key?(m[1]) }
    return "no GRCh38 genomic HGVS" unless expression

    accession, start, stop, change = GENOMIC.match(expression).captures
    chrom = Grch38Contigs::ACCESSION_TO_LABEL.fetch(accession)
    start = start.to_i
    stop = (stop || start).to_i
    # A structural change is scored by the ClinGen CNV standard, and ACMG/AMP
    # declines it, so it has nothing to compare here.
    return "longer than #{MAX_SPAN} bp (structural)" if stop - start + 1 > MAX_SPAN
    case change
    when /\A([ACGT])>([ACGT])\z/
      ref, alt = Regexp.last_match.captures
      return "reference base differs" unless @fasta.fetch(chrom, start, start) == ref

      { chrom: chrom, pos: start, ref: ref, alt: alt }
    when /\Adel[ACGT]*\z/
      anchor = @fasta.fetch(chrom, start - 1, start - 1)
      { chrom: chrom, pos: start - 1, ref: anchor + @fasta.fetch(chrom, start, stop), alt: anchor }
    when /\Adup[ACGT]*\z/
      # Written as the copy inserted before the original, which is the
      # left-anchored form. At the 3' end, normalization moves it back by its own
      # length, past the records in between.
      anchor = @fasta.fetch(chrom, start - 1, start - 1)
      { chrom: chrom, pos: start - 1, ref: anchor, alt: anchor + @fasta.fetch(chrom, start, stop) }
    when /\Ains([ACGT]+)\z/
      anchor = @fasta.fetch(chrom, start, start)
      { chrom: chrom, pos: start, ref: anchor, alt: anchor + Regexp.last_match(1) }
    when /\Adelins([ACGT]+)\z/
      { chrom: chrom, pos: start, ref: @fasta.fetch(chrom, start, stop), alt: Regexp.last_match(1) }
    else
      "change form not converted (#{change.to_s[0, 12]})"
    end
  end

  def write_vcf(path, by_allele)
    contigs = Grch38Contigs::ACCESSION_TO_LABEL.values.uniq
    order = contigs.each_with_index.to_h
    File.open(path, "w") do |out|
      out.puts "##fileformat=VCFv4.2"
      out.puts "##reference=GRCh38"
      contigs.each { |label| out.puts "##contig=<ID=#{label},length=#{@fasta.length(label)}>" if @fasta.length(label) }
      out.puts '##INFO=<ID=CAID,Number=1,Type=String,Description="ClinGen Allele Registry id of the curated variant">'
      out.puts '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">'
      out.puts "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tCURATED"
      by_allele.sort_by { |a, _| [ order.fetch(a[:chrom], 99), a[:pos] ] }.each do |allele, caid|
        out.puts [ allele[:chrom], allele[:pos], ".", allele[:ref], allele[:alt], ".", "PASS",
                   "CAID=#{caid}", "GT", "0/1" ].join("\t")
      end
    end
  end

  # Bases out of an indexed FASTA (.fai), 1-based inclusive, without a subprocess
  # per variant.
  class FastaReader
    def initialize(path)
      @path = path
      @index = File.readlines("#{path}.fai").to_h do |line|
        name, length, offset, bases, width = line.split("\t")
        [ name, [ length.to_i, offset.to_i, bases.to_i, width.to_i ] ]
      end
    end

    def length(name) = @index.dig(name, 0)

    def fetch(name, start, stop)
      length, offset, bases, width = @index.fetch(name)
      raise ArgumentError, "#{name}:#{start}-#{stop} is outside the sequence" if start < 1 || stop > length || stop < start

      File.open(@path, "rb") do |io|
        first = offset + ((start - 1) / bases) * width + ((start - 1) % bases)
        last = offset + ((stop - 1) / bases) * width + ((stop - 1) % bases)
        io.seek(first)
        io.read(last - first + 1).delete("\r\n").upcase
      end
    end
  end
end
