# Merges separately-called single-sample VCFs (e.g. GIAB HG002/HG003/HG004 benchmark
# files) into one multi-sample VCF, then ingests it as a NON-joint-called run.
#
# Why this is its own step, and why joint_called is false:
#   Benchmark/per-sample VCFs list only each sample's variant sites. A site present
#   in the proband but absent from a parent's file is NOT hom-ref — it is simply not
#   asserted. bcftools merge fills those with ./. (no-call), which is correct, and
#   the ingest + inheritance deriver treat ./. as a no-call (never hom-ref). The run
#   is flagged joint_called=false so any de novo it yields is de_novo_unconfirmed.
#
# The bioservice does the bcftools work (POST /process/vcf-normalize): it
# normalizes each input (bcftools norm -m -any -f REF) before the merge so that
# variants shared across files — possibly from different GIAB releases — share one
# canonical representation and actually line up. Index files are written inside
# work_dir; the caller's input files and directory are never modified.
class TrioMerger
  class Error < StandardError; end

  # inputs:       [{ path:, role:, structural_paths: [], mitochondrial_path: }]
  #               with role in Sample::PEDIGREE_ROLES; structural_paths are that
  #               person's copy-number and structural-variant VCFs, and
  #               mitochondrial_path (optional) their separate chrM VCF.
  # reference:    as for VcfNormalizer — :configured (the bioservice host's
  #               GRCh38), a FASTA path, or :none for already-normalized inputs.
  # source_build: GRCh37 lifts every file to GRCh38 first (BCFtools/liftover).
  def initialize(inputs:, work_dir:, reference: :configured, region: nil,
                 assembly: Grch38Contigs::ASSEMBLY_ACCESSION, source_build: AssemblyGuard::GRCH38)
    @inputs = inputs
    @reference = reference
    @work_dir = work_dir
    @region = region
    @assembly = assembly
    @source_build = source_build
  end

  # Produce the merged multi-sample VCF. Returns { merged_path:, sample_roles:, status:,
  # receipt: } — the status and receipt are the bioservice's account of what it did.
  #
  # Each file's build is checked first, as a single file's is: merging a GRCh37
  # file would replace "this file is GRCh37" with a wall of REF-mismatch errors.
  # A wrong build raises AssemblyGuard::WrongAssembly and a refusal passes through
  # as VcfNormalizer::Refused, so a job fails on either without a retry the same
  # way it does for a single file.
  def merge!
    detection = check_builds!
    manifest = VcfNormalizer.request!(
      inputs: @inputs.map do |input|
        { path: input[:path], role: input[:role], structural_paths: Array(input[:structural_paths]),
          mitochondrial_path: input[:mitochondrial_path] }.compact
      end,
      work_dir: @work_dir, reference: @reference, region: @region, source_build: @source_build
    )
    liftover = VcfNormalizer.liftover_receipt(manifest, detection)
    { merged_path: manifest.fetch("normalized_path"), sample_roles: manifest.fetch("sample_roles"),
      status: manifest.fetch("status"), receipt: manifest.fetch("receipt"),
      tool_versions: { "_normalize" => manifest.fetch("receipt"), "_liftover" => liftover }.compact }
  rescue VcfNormalizer::Refused
    raise
  rescue VcfNormalizer::Error => e
    raise Error, e.message
  end

  # Merge, then ingest the result as a non-joint-called trio with explicit roles.
  def merge_and_ingest!(job, max_records: nil)
    result = merge!
    job.update!(genome_file_path: result[:merged_path])
    VcfTableIngester.new(
      job, assembly_accession: @assembly,
      sample_roles: result[:sample_roles], joint_called: false, max_records: max_records,
      # It normalized; saying "input_trusted" claimed the opposite on the results
      # page, which renders this field verbatim. The bioservice says which kind.
      normalization_status: result[:status], tool_versions: result[:tool_versions]
    ).ingest!
  end

  private

  # Every file is checked before any is merged, and every wrong one is named: a
  # trio usually comes from one pipeline, so one GRCh37 file is rarely alone, and
  # finding them one upload at a time would take three. Returns the first file
  # that names its build, for the liftover receipt.
  def check_builds!
    files = @inputs.flat_map do |input|
      [ [ input, input[:path] ],
        *[ *Array(input[:structural_paths]), *input[:mitochondrial_path] ].map { |path| [ input, path ] } ]
    end
    detections = []
    wrong = files.filter_map do |input, path|
      detections << VcfNormalizer.check_build!(path, source_build: @source_build)
      nil
    rescue AssemblyGuard::WrongAssembly => e
      [ input, path, e ]
    end
    if wrong.any?
      message = wrong.map { |input, path, e| "#{input[:role]} (#{File.basename(path)}): #{e.message}" }
      raise AssemblyGuard::WrongAssembly.new(message.join("\n\n"), detected: wrong.first.last.detected)
    end
    detections.find { |detection| !detection.unknown? } || detections.first
  end
end
