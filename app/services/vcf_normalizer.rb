# Puts a submitted VCF into the one representation every catalog is keyed on,
# before anything tries to look a variant up in them.
#
# Why this is not optional. Every annotation source matches on exact
# `(pos, ref, alt)`; gnomAD, dbNSFP and ClinVar all hold split, left-aligned
# alleles. A submitted indel that is neither misses all of them, comes back with
# no frequency, and is then *promoted* by `lt_or_null` as a novel variant — the
# rarity filter reading a representation mismatch as biological novelty. Measured
# on a real record: `chr1:1000100 GCG>G,GC` left-aligns to `chr1:1000094 CCG>C`
# and `chr1:1000101 CG>C`. Six bases is the whole difference between an answer
# and a silent miss, and indels are roughly a fifth of a genome's calls.
#
# Until 2026-09-04 only the trio path normalized; a single-file web upload went
# straight into the ingester with `normalization_status: "input_trusted"`, which
# was true only in the sense that nobody had checked.
#
# bcftools runs in the bioservice (POST /process/vcf-normalize), like every other
# tool: bioservice/pipelines/vcf_normalize.py runs it, and
# bioservice/services/vcf_normalization.py documents what each flag is for. This
# class keeps the part that must stay here — reading the submitted file's build
# before anything rewrites it — and turns the bioservice's normalization.json
# back into a Result.
#
# REF is checked against the bioservice host's own GRCh38 (its
# REFERENCE_FASTA_PATH), so Rails never has to know where the pipeline host keeps
# it. A host without one refuses the upload rather than quietly skipping the check.
require "zlib"

class VcfNormalizer
  class Error < StandardError; end

  # The bioservice said no: a REF mismatch, an undeclared tag, a missing file, or
  # no GRCh38 reference on its host. Asking again meets the same answer, so a job
  # fails on this rather than retrying.
  class Refused < Error; end

  # The INFO key bcftools writes the original record into. Read back by
  # VcfTableIngester; the bioservice writes the same key.
  OLD_REC_TAG = "OLD_REC".freeze

  # normalization_status values. These reach the results page, so they say what
  # was actually done rather than grading it.
  FAIL_CLOSED = "normalized_ref_checked".freeze   # -c e -f ran: REF verified against GRCh38
  SPLIT_ONLY  = "split_no_reference".freeze       # representation only; REF unverified
  NOT_APPLICABLE = "n/a".freeze

  Result = Data.define(:path, :status, :receipt, :liftover) do
    def initialize(path:, status:, receipt:, liftover: nil) = super
    def fail_closed? = status == FAIL_CLOSED

    # The stage receipts this normalization adds to a run.
    def tool_versions
      { "_normalize" => receipt, "_liftover" => liftover }.compact
    end
  end

  # source:    the submitted VCF. Never modified.
  # work_dir:  where the normalized copy and its index go.
  # reference: :configured (the bioservice host's GRCh38), a FASTA path, or :none
  #            for a representation-only split without the REF check.
  def initialize(source:, work_dir:, reference: :configured, source_build: AssemblyGuard::GRCH38,
                 structural_paths: [], mitochondrial_path: nil, detection: nil)
    @source = source
    @work_dir = work_dir
    @reference = reference
    @source_build = source_build
    @structural_paths = structural_paths
    @mitochondrial_path = mitochondrial_path
    @detection = detection
  end

  # Public: the header lines of a submitted file, for a caller that needs to read
  # it before the bioservice rewrites it. AssemblyGuard is the one that does — the
  # build has to be established from what the submitter sent, not from bcftools'
  # output.
  def self.each_header_line(path)
    opener = path.to_s.end_with?(".gz", ".bgz", ".gzip") ? Zlib::GzipReader : File
    opener.open(path) do |io|
      while (line = io.gets)
        return if line.start_with?("#CHROM")
        yield line
      end
    end
  end

  # Guard the submitted file's build, then normalize it.
  #
  # The order is the whole reason this is one method rather than two calls at each
  # site. The guard has to read what the submitter *sent*: normalizing first hands
  # a GRCh37 file to `-c e`, which fails on REF mismatches — true, but it replaces
  # AssemblyGuard's "this file is GRCh37, here is what to do" with a wall of
  # position errors. Getting that backwards is a mistake made once already, and
  # every caller assembling the sequence for itself is an invitation to make it
  # again.
  #
  # Raises AssemblyGuard::WrongAssembly for a file on a build other than the one
  # declared, before any work. `source_build` GRCh37 is the submitter asking for
  # the liftover; `structural_paths` are the same person's copy-number and
  # structural-variant VCFs, which join the run; `mitochondrial_path` is a
  # separate chrM VCF of the same samples, joined to the source first.
  def self.prepare!(source:, work_dir:, reference: :configured, source_build: AssemblyGuard::GRCH38,
                    structural_paths: [], mitochondrial_path: nil)
    detection = check_build!(source, source_build: source_build)
    [ *structural_paths, *mitochondrial_path ].each { |path| check_build!(path, source_build: source_build) }
    new(source: source, work_dir: work_dir, reference: reference, source_build: source_build,
        structural_paths: structural_paths, mitochondrial_path: mitochondrial_path,
        detection: detection).normalize!
  end

  # Refuses a file positively identified as a build other than the declared one,
  # from the header the submitter sent. Every input is checked this way before it
  # is normalized — a single file here, each trio file in TrioMerger. Returns
  # AssemblyGuard's Detection.
  def self.check_build!(path, source_build: AssemblyGuard::GRCH38)
    assembly_lines = []
    each_header_line(path) { |line| assembly_lines << line if AssemblyGuard.relevant?(line) }
    AssemblyGuard.check!(assembly_lines, source_build: source_build)
  end

  # The run's `_liftover` receipt: what the bioservice measured, and what the
  # submitted header said about its build before anything was lifted. Nil for a
  # file that was not lifted.
  def self.liftover_receipt(manifest, detection = nil)
    lifted = manifest.dig("receipt", "liftover") or return nil
    return lifted if detection.nil?

    lifted.merge("submitted_header" => { "detected" => detection.build, "evidence" => detection.evidence })
  end

  # Asks the bioservice to normalize inputs ([{ path:, role: }]; several are
  # merged) and returns its normalization.json as a Hash. `reference` is as for
  # #initialize.
  #
  # Raises Refused with the bioservice's message when it says no — a REF mismatch
  # names the position, which is what a submitter needs — and Error when the answer
  # names output that is not there, so a run is never ingested from a file that
  # does not exist. BioServiceClient::Unavailable passes through: an unreachable
  # service is not a problem with the files.
  def self.request!(inputs:, work_dir:, reference: :configured, region: nil,
                    source_build: AssemblyGuard::GRCH38)
    answer = BioServiceClient.normalize_vcf(inputs: inputs, work_dir: work_dir, region: region,
                                            source_build: source_build,
                                            **reference_options(reference))
    raise Refused, answer["error"].presence || "normalization refused" unless answer["success"]

    manifest_path = answer["manifest_path"].to_s
    raise Error, "normalization wrote no manifest at #{manifest_path}" unless File.file?(manifest_path)

    manifest = JSON.parse(File.read(manifest_path))
    unless File.size?(manifest["normalized_path"].to_s)
      raise Error, "normalization named #{manifest['normalized_path'].inspect}, which is missing or empty"
    end
    manifest
  rescue BioServiceClient::Unavailable
    raise
  rescue BioServiceClient::Error, JSON::ParserError => e
    raise Error, e.message
  end

  # nil is refused rather than read as "no reference": that is how a quiet
  # split-only run used to happen on a host that had simply not configured one.
  def self.reference_options(reference)
    case reference
    when :configured then { reference: nil, check_ref: true }
    when :none then { reference: nil, check_ref: false }
    when String, Pathname then { reference: reference.to_s, check_ref: true }
    else raise ArgumentError, "reference must be :configured, :none or a FASTA path, not #{reference.inspect}"
    end
  end
  private_class_method :reference_options

  def normalize!
    manifest = self.class.request!(
      inputs: [ { path: @source, structural_paths: @structural_paths, mitochondrial_path: @mitochondrial_path }.compact ],
      work_dir: @work_dir,
      reference: @reference, source_build: @source_build
    )
    Result.new(path: manifest.fetch("normalized_path"), status: manifest.fetch("status"),
               receipt: manifest.fetch("receipt"),
               liftover: self.class.liftover_receipt(manifest, @detection))
  end
end
