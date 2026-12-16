# Reads a VCF header and says which genome build wrote it, so a GRCh37 file
# cannot be ingested as GRCh38.
#
# Why this has to exist at all: `chr1` is `chr1` in both builds, so a GRCh37 VCF
# passes every contig check the ingester makes and lands with GRCh38 stamped on
# it. Nothing after that can notice — the coordinates are valid, they are simply
# the wrong ones — and every catalog lookup returns a confident answer about a
# different locus. That is the failure mode the whole availability contract
# exists to prevent, arriving through the one door the contract does not watch.
#
# It is not hypothetical for this project: the NeWGS study these methods
# reproduce aligned to GRCh37.
#
# The legacy path has guarded this since the beginning
# (`VCFileParser._detect_assembly`); the canonical path never did. This is that
# logic in Ruby, and the two are kept deliberately identical — same signals, same
# precedence, same tokens — because two guards that disagree are worse than one.
#
# **An unreadable build is not a wrong build.** A minimal site-only header
# carries no signal, and rejecting it would refuse a large class of legitimate
# files to catch a small one. Absence of evidence passes and is recorded as such;
# only positive evidence of a non-GRCh38 build fails.
class AssemblyGuard
  class WrongAssembly < StandardError
    attr_reader :detected
    def initialize(message, detected:)
      @detected = detected
      super(message)
    end
  end

  GRCH38 = "GRCh38".freeze
  GRCH37 = "GRCh37".freeze
  CHM13  = "T2T-CHM13".freeze

  # Detection tables, not general reference data — they exist to tell builds apart
  # and are kept adjacent so that claim stays checkable. Every length below is
  # unique across all three tables, which is what makes a single contig line
  # sufficient evidence.
  #
  # The one exception is deliberate and is why CHM13 has no chrM entry: CHM13v2.0
  # and GRCh38 both carry the rCRS at 16,569 bases, so a chrM line cannot tell them
  # apart and including it would make `chrM` claim to be evidence of GRCh38 for a
  # CHM13 file. (hg19's chrM is 16,571, so it does discriminate GRCh37.)
  #
  # Contig *names* live in Grch38Contigs, which owns the label/accession bridge.
  GRCH38_LENGTHS = {
    "chr1" => 248_956_422, "chr2" => 242_193_529, "chr3" => 198_295_559,
    "chr4" => 190_214_555, "chr5" => 181_538_259, "chr6" => 170_805_979,
    "chr7" => 159_345_973, "chr8" => 145_138_636, "chr9" => 138_394_717,
    "chr10" => 133_797_422, "chr11" => 135_086_622, "chr12" => 133_275_309,
    "chr13" => 114_364_328, "chr14" => 107_043_718, "chr15" => 101_991_189,
    "chr16" => 90_338_345, "chr17" => 83_257_441, "chr18" => 80_373_285,
    "chr19" => 58_617_616, "chr20" => 64_444_167, "chr21" => 46_709_983,
    "chr22" => 50_818_468, "chrX" => 156_040_895, "chrY" => 57_227_415,
    "chrM" => 16_569
  }.freeze

  GRCH37_LENGTHS = {
    "chr1" => 249_250_621, "chr2" => 243_199_373, "chr3" => 198_022_430,
    "chr4" => 191_154_276, "chr5" => 180_915_260, "chr6" => 171_115_067,
    "chr7" => 159_138_663, "chr8" => 146_364_022, "chr9" => 141_213_431,
    "chr10" => 135_534_747, "chr11" => 135_006_516, "chr12" => 133_851_895,
    "chr13" => 115_169_878, "chr14" => 107_349_540, "chr15" => 102_531_392,
    "chr16" => 90_354_753, "chr17" => 81_195_210, "chr18" => 78_077_248,
    "chr19" => 59_128_983, "chr20" => 63_025_520, "chr21" => 48_129_895,
    "chr22" => 51_304_566, "chrX" => 155_270_560, "chrY" => 59_373_566,
    "chrM" => 16_571
  }.freeze

  # T2T-CHM13v2.0, from UCSC's `hs1.chrom.sizes`. A different assembly of the same
  # species: `chr1` position 1,000,000 is a real and different locus in it, which
  # is exactly the hazard this class exists for. Without this table a CHM13 file
  # matched nothing, detected as unknown, and was ingested as GRCh38.
  CHM13_LENGTHS = {
    "chr1" => 248_387_328, "chr2" => 242_696_752, "chr3" => 201_105_948,
    "chr4" => 193_574_945, "chr5" => 182_045_439, "chr6" => 172_126_628,
    "chr7" => 160_567_428, "chr8" => 146_259_331, "chr9" => 150_617_247,
    "chr10" => 134_758_134, "chr11" => 135_127_769, "chr12" => 133_324_548,
    "chr13" => 113_566_686, "chr14" => 101_161_492, "chr15" => 99_753_195,
    "chr16" => 96_330_374, "chr17" => 84_276_897, "chr18" => 80_542_538,
    "chr19" => 61_707_364, "chr20" => 66_210_255, "chr21" => 45_090_682,
    "chr22" => 51_324_926, "chrX" => 154_259_566, "chrY" => 62_460_029
    # chrM omitted on purpose — identical to GRCh38's. See above.
  }.freeze

  # Build names as they appear in `##reference` / `##assembly` strings and in a
  # contig's `assembly=` attribute. The older builds are grouped with GRCh37
  # because for them the only decision is GRCh38 or not.
  GRCH37_TOKENS = %w[grch37 hg19 hg18 ncbi36 ncbi35 b37 b36 grch36].freeze
  GRCH38_TOKENS = %w[grch38 hg38].freeze
  CHM13_TOKENS  = %w[chm13 t2t].freeze

  # Every build this pipeline refuses, tested in this order. A build belongs here
  # when its coordinates are valid GRCh38 coordinates for a different locus —
  # which is true of any other assembly of the same genome, and is the reason a
  # silent pass is worse than a refusal.
  REFUSED_LENGTHS = { GRCH37 => GRCH37_LENGTHS, CHM13 => CHM13_LENGTHS }.freeze
  REFUSED_TOKENS  = { GRCH37 => GRCH37_TOKENS, CHM13 => CHM13_TOKENS }.freeze

  CONTIG_LINE   = /\A##contig=<([^>]*)>/i
  BUILD_LINE    = /\A##(reference|assembly)/i
  RELEVANT_LINE = /\A##(contig|reference|assembly)/i

  # What the header said, and what said it. The evidence travels with the answer
  # because it lands in the run's receipt: "this run is GRCh38" is worth much less
  # than "this run is GRCh38 because chr1 was 248,956,422 bases long".
  Detection = Data.define(:build, :evidence) do
    def unknown? = build.nil?
    def grch38? = build == GRCH38

    def to_receipt(declared:)
      {
        "detected" => build,
        "evidence" => evidence,
        "declared" => declared,
        "checked_at" => Time.current.utc.iso8601
      }
    end
  end

  # True for the header lines this class reads, so a caller streaming a multi-
  # million-line VCF can collect just those rather than the whole header.
  def self.relevant?(line) = line.match?(RELEVANT_LINE)

  # Returns a Detection. `build` is "GRCh37"/"GRCh38" where the header carries a
  # positive signal, else nil.
  #
  # Precedence is deliberate and matches the Python: a single GRCh37 signal ends
  # the scan, while GRCh38 signals are only remembered. A header that somehow
  # carries both is a file to refuse, not to average — and refusing is what
  # returning GRCh37 causes.
  def self.detect(header_lines)
    grch38_evidence = nil

    Array(header_lines).each do |raw|
      line = raw.to_s.strip

      if (match = CONTIG_LINE.match(line))
        attrs = parse_attributes(match[1])

        label = Grch38Contigs.canonical_label(attrs["id"].to_s)
        length = Integer(attrs["length"].to_s, exception: false)
        # Quote the contig as the file names it ("1", not "chr1") so the submitter
        # can find the line; the lengths are looked up by canonical label.
        named = attrs["id"].to_s.strip
        if label && length
          REFUSED_LENGTHS.each do |build, lengths|
            return detected(build, "contig #{named} is #{length} bases, the #{build} length") if
              lengths[label] == length
          end
          grch38_evidence ||= "contig #{named} is #{length} bases, the GRCh38 length" if
            GRCH38_LENGTHS[label] == length
        end

        assembly = attrs["assembly"].to_s.downcase
        REFUSED_TOKENS.each do |build, tokens|
          return detected(build, "contig assembly= names #{attrs['assembly']}") if
            token?(assembly, tokens)
        end
        grch38_evidence ||= "contig assembly= names #{attrs['assembly']}" if
          token?(assembly, GRCH38_TOKENS)

      elsif line.match?(BUILD_LINE)
        low = line.downcase
        REFUSED_TOKENS.each do |build, tokens|
          return detected(build, "header line names a #{build} build: #{line}") if
            token?(low, tokens)
        end
        grch38_evidence ||= "header line names a GRCh38 build: #{line}" if
          token?(low, GRCH38_TOKENS)
      end
    end

    grch38_evidence ? detected(GRCH38, grch38_evidence) : detected(nil, nil)
  end

  # The builds a submitter can declare. GRCh37 means "lift it to GRCh38 first",
  # which the bioservice does with BCFtools/liftover; nothing is ever lifted
  # unless it was declared.
  SOURCE_BUILDS = [ GRCH38, GRCH37 ].freeze

  # Detect, and refuse anything positively identified as a build other than the
  # one declared. Returns the Detection so the caller can record it.
  #
  # Declaring GRCh37 is how a submitter asks for the liftover, so a GRCh37 file
  # is refused without that declaration — its coordinates are valid GRCh38
  # coordinates for different positions — and a file declared GRCh37 is refused
  # when its header proves another build. A header with no build signal passes
  # either way; for GRCh37 the liftover then checks every REF against GRCh37.
  def self.check!(header_lines, source_build: GRCH38)
    detection = detect(header_lines)
    return detection if detection.build.nil? || detection.build == source_build

    if source_build == GRCH37
      raise WrongAssembly.new(
        "This file was submitted as GRCh37 to be lifted over, but it is " \
        "#{detection.build} — #{detection.evidence}. #{
          detection.grch38? ? 'Submit it as GRCh38, without the liftover.' :
                              "EUGLID lifts GRCh37 to GRCh38 only; #{detection.build} is not supported."}",
        detected: detection.build
      )
    end

    advice = detection.build == GRCH37 ?
      "Submit it with \"Lift over from GRCh37\" ticked (source_build=GRCh37 through the API), " \
      "and EUGLID lifts it to GRCh38 with BCFtools/liftover first." :
      "Lift the file over to GRCh38 before uploading."
    raise WrongAssembly.new(
      "This file is #{detection.build} — #{detection.evidence}. EUGLID annotates " \
      "against GRCh38, and #{detection.build} coordinates are valid GRCh38 " \
      "coordinates for different positions, so every catalog lookup would return a " \
      "confident answer about the wrong locus. #{advice}",
      detected: detection.build
    )
  end

  # `##contig=<ID=chr1,length=248956422,assembly=GRCh38>` -> the inner attributes,
  # keys downcased. Values keep their case: they are reported back in the evidence.
  def self.parse_attributes(body)
    body.to_s.split(",").each_with_object({}) do |pair, attrs|
      key, value = pair.split("=", 2)
      next if value.nil?
      attrs[key.strip.downcase] = value.strip
    end
  end
  private_class_method :parse_attributes

  def self.token?(haystack, tokens) = tokens.any? { |t| haystack.include?(t) }
  private_class_method :token?

  def self.detected(build, evidence) = Detection.new(build: build, evidence: evidence)
  private_class_method :detected
end
