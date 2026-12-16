# Streams a plain/normalized VCF into the canonical schema — Producer A at the
# genotype level (the cheapest, highest-value native step: it alone makes multi-
# sample and singleton VCF submission work). Writes the SAME tables as the annotated
# table ingester; it simply has no rich annotation payload.
#
# Scope and honesty:
# - Reads the full bgzip stream (base class open_lines), never just the first block.
# - Records site QC from INFO, and splits multi-allelic sites per-ALT for callers
#   that hand it a raw file. Web jobs no longer do: VariantIngestJob runs
#   VcfNormalizer first, so rows arrive already split and left-aligned against
#   GRCh38, and `run_variants.multi_allelic` comes from the pre-split record
#   bcftools recorded in INFO rather than from this row's ALT count. A direct
#   caller that skips normalization still gets the in-Ruby split, and a run that
#   was never normalized says so in `normalization_status`.
# - Emits a variant_call for EVERY sample at each allele — including a confident 0/0
#   — so Stage B can tell a hom-ref parent from a ./. no-call. That distinction is
#   the core of the de novo no-call guard and must not be discarded here.
class VcfTableIngester < VariantTableIngester
  # VCF fixed columns (0-based).
  CHROM = 0; POS = 1; ID = 2; REF = 3; ALT = 4; QUAL = 5; FILTER = 6; INFO = 7; FORMAT = 8
  FIRST_SAMPLE = 9

  # INFO/FORMAT key -> canonical field, for site QC and available_fields reporting.
  INFO_FIELDS = {
    "DP" => "site_depth", "VQSLOD" => "vqslod", "FS" => "fs", "QD" => "qd",
    "MQ" => "mq", "MQRankSum" => "mq_rank_sum", "ReadPosRankSum" => "read_pos_rank_sum"
  }.freeze
  INFO_TYPES = {
    "site_depth" => "integer", "vqslod" => "float", "fs" => "float", "qd" => "float",
    "mq" => "float", "mq_rank_sum" => "float", "read_pos_rank_sum" => "float"
  }.freeze
  FORMAT_FIELDS = {
    "GT" => "genotype", "AD" => "allele_depth", "DP" => "depth", "GQ" => "genotype_quality",
    "PL" => "phred_likelihoods", "PS" => "phase_set", "VAF" => "vaf", "AF" => "vaf"
  }.freeze

  private

  def read_header_and_prepare!
    caller_source = nil
    info_ids = []
    format_ids = []
    assembly_lines = []

    while (line = @io.gets)
      if line.start_with?("##")
        caller_source ||= line[/\A##source=(.+)/, 1]&.strip
        if (m = line.match(/\A##INFO=<ID=([^,>]+)/)) then info_ids << m[1] end
        if (m = line.match(/\A##FORMAT=<ID=([^,>]+)/)) then format_ids << m[1] end
        # Only the three line kinds the guard reads, so a header carrying a
        # contig line per scaffold does not accumulate the whole thing.
        assembly_lines << line if AssemblyGuard.relevant?(line)
        next
      elsif line.start_with?("#CHROM")
        # Before the run row exists, and before a single data line is read: a
        # GRCh37 file must cost nothing and leave nothing behind. Raises
        # AssemblyGuard::WrongAssembly, which VariantIngestJob fails the job on
        # without a Sidekiq retry — a retry would re-read the same header.
        detection = AssemblyGuard.check!(assembly_lines)

        cols = split_row(line.chomp)
        @sample_names = cols[FIRST_SAMPLE..] || []
        @run = create_run!(caller_source, info_ids, format_ids, detection)
        @sample_id_by_ordinal = create_samples!(@run)
        return
      end
    end
    raise UnrecognizedFormat, "no #CHROM header line found — not a VCF"
  end

  def create_run!(caller_source, info_ids, format_ids, detection = nil)
    roles = @sample_names.map { |n| effective_role(n, sample_count: @sample_names.size) }
    design = StudyDesignResolver.resolve(sample_count: @sample_names.size, roles: roles)

    AnalysisRun.create!(
      job: @job,
      assembly_accession: @assembly,
      annotation_provider: AnalysisRun::PROVIDER_NATIVE,
      annotation_profile: nil,
      study_design: design,
      # A single uploaded multi-sample VCF is joint-called; a lone sample: N/A; a
      # merge of separate per-sample files: forced false by the caller.
      joint_called: resolved_joint_called(@sample_names.size),
      variant_caller: caller_source,
      available_fields: computed_available_fields(info_ids, format_ids),
      normalization_status: @normalization_status || "input_trusted",
      reference_fasta_md5: @reference_fasta_md5,
      # The build receipt sits beside the other stage receipts. "GRCh38" on a run
      # whose header proved it and "GRCh38" on a run that merely declared it are
      # different claims, and a reader has to be able to tell them apart. A
      # lifted run's coordinates were computed by a chain rather than called, and
      # its `_liftover` receipt (from the caller) says so beside this one.
      tool_versions: @initial_tool_versions.merge(assembly_receipt(detection)),
      pipeline_version: pipeline_version,
      # What the submitter said the patient has (F9/E3). Carried from the job
      # because it is typed into the upload form minutes before this run exists.
      phenotype_terms: submitted_phenotype_terms
    )
  end

  def assembly_receipt(detection)
    return {} if detection.nil?
    { "_assembly" => detection.to_receipt(declared: @assembly) }
  end

  # Also notes which samples are male, for the hemizygous reading of their X and
  # Y in sample_calls. Before the workers fork, so each inherits it.
  def create_samples!(run)
    map = {}
    @male_ordinals = Set.new
    @sample_names.each_with_index do |name, ordinal|
      role = effective_role(name, sample_count: @sample_names.size)
      sample = run.samples.create!(
        name: name, ordinal: ordinal, **sample_attributes(name, role)
      )
      map[ordinal] = sample.id
      @male_ordinals << ordinal if sample.sex == PedigreeFile::MALE
    end
    map
  end

  # Which canonical fields this run can be filtered on. Always: zygosity, qual,
  # filter_status. Plus whatever INFO/FORMAT the header declares. The filter engine
  # uses this to answer "field unavailable in this run" instead of matching nothing.
  #
  # INFO keys with no canonical column are published under an `info.` namespace and
  # resolve against run_variants.extra, where parse_info has always put them. The
  # namespace is what keeps them from colliding with a column or an annotation key,
  # and it makes a filter definition say plainly that the value came from this
  # file's INFO rather than from a catalog.
  #
  # This is how a caller's own quality vocabulary becomes filterable. GIAB's VCFs
  # carry no GATK annotations at all -- they are an arbitrated merge across
  # platforms, not one caller's output, so QD/MQ/FS/VQSLOD do not exist. What they
  # carry instead is better: `platforms` counts how many independent sequencing
  # technologies agreed (>=3 for 98.1% of chr1 records) and `difficultregion` flags
  # the 22.1% sitting in segdups, tandem repeats or low-complexity sequence. Those
  # were parsed and stored from the beginning and simply had no name a filter could
  # use.
  # Whether this file went through the splitter without the tag that preserves what
  # was split. Both normalization statuses split; only `--old-rec-tag` records it.
  def normalized_without_old_rec?
    @normalization_status.present? && @normalization_status != "input_trusted"
  end

  def computed_available_fields(info_ids, format_ids)
    fields = %w[zygosity qual filter_status]
    # F1b. Published only when the run can actually answer it. On a file split by a
    # bcftools too old for --old-rec-tag the column is NULL on every row, and a
    # field that is unknown everywhere is not one a pass can filter on.
    fields << "multi_allelic" unless normalized_without_old_rec? &&
                                     !info_ids.include?(VcfNormalizer::OLD_REC_TAG)
    info_ids.each do |id|
      # Our own normalization artifact, not the caller's vocabulary. Publishing it
      # would offer `info.OLD_REC` as a filterable field on every normalized run.
      next if id == VcfNormalizer::OLD_REC_TAG
      if INFO_FIELDS.key?(id)
        fields << INFO_FIELDS[id]
      else
        fields << "#{FilterSetEvaluator::INFO_PREFIX}#{id}"
      end
    end
    format_ids.each do |id|
      f = FORMAT_FIELDS[id]
      next unless f
      # AD yields three filterable things, not one: both depths and the ratio
      # vaf_from derives. Publishing only allele_depth_alt left the other two
      # populated in the table and unreachable from a filter.
      if f == "allele_depth"
        fields.concat(%w[allele_depth_ref allele_depth_alt vaf])
      else
        fields << f
      end
    end
    fields.uniq
  end

  # Which worker loads this line, as an unbounded integer. An allele is its
  # contig and position (and bases), so routing by contig and 64 kb block keeps
  # every repeat of an allele in one worker, where seen_allele! drops it, while
  # neighbouring blocks spread the file evenly. The contig is resolved as
  # parse_row resolves it, so "1" and "chr1" in one file cannot split an allele.
  def worker_for(line)
    first = line.index("\t") or return 0
    second = line.index("\t", first + 1) or return 0
    contig = line[0, first]
    base = (@route_bases ||= {})[contig] ||= Zlib.crc32(Grch38Contigs.accession_for(contig) || contig)
    base + (line[first + 1...second].to_i >> 16)
  end

  def parse_row(cols)
    return reject("short row") if cols.size <= INFO
    chrom = cols[CHROM]
    pos   = Integer(cols[POS], exception: false)
    ref   = cols[REF].to_s
    alt_field = cols[ALT].to_s
    return reject("missing locus") if chrom.blank? || pos.nil? || ref.empty? || alt_field.empty? || alt_field == "."

    accession = Grch38Contigs.accession_for(chrom)
    return reject("unrecognized contig #{chrom.inspect}") if accession.nil?

    alts = alt_field.split(",")
    # A gVCF's reference-block allele means "anything not listed" and is not a
    # variant. Normalization removes it; a file that skipped normalization would
    # otherwise load every block as a symbolic copy-number call.
    alts -= Allele::GVCF_PLACEHOLDER_ALTS
    return reject("gVCF reference block") if alts.empty?

    info = parse_info(cols[INFO])
    qc = site_qc_from(cols, info)

    # A normalized file arrives already split, so this row carries one ALT and the
    # multi-allelic fact would be lost — except that bcftools was asked to record
    # the pre-split record in INFO. Where it did, that is the authority for both
    # `multi_allelic` and `original_key`; where it did not (an unnormalized file,
    # or a bcftools too old for --old-rec-tag), fall back to reading this row.
    original = parse_old_rec(info[VcfNormalizer::OLD_REC_TAG])
    multi = if original
      original[:multi_allelic]
    elsif normalized_without_old_rec?
      # Split, and the pre-split record was not recorded — bcftools below 1.16 has
      # no --old-rec-tag. This row carries one ALT because the splitter made it
      # so, not because the caller submitted one, and `false` here would be a
      # definite answer about a site nobody examined. nil is the truth, and
      # computed_available_fields drops the field so the cascade says NOT
      # EVALUATED instead of filtering on it.
      nil
    else
      alts.size > 1
    end
    original_key = original&.dig(:key) || "#{chrom}:#{pos}:#{ref}:#{alt_field}"

    format_keys = (cols[FORMAT] || "").split(":")
    sample_fields = (cols[FIRST_SAMPLE..] || []).map { |v| format_keys.zip(v.to_s.split(":")).to_h }

    all_alts = alt_field.split(",")
    alts.map do |alt|
      k = all_alts.index(alt) + 1
      end_pos = variant_end(pos, ref, alt, info)
      hash = Allele.canonical_hash(
        assembly_accession: @assembly, chromosome_accession: accession, pos: pos, ref: ref, alt: alt,
        end_pos: end_pos
      )
      {
        allele_hash: hash,
        allele: {
          assembly_accession: @assembly, chromosome_accession: accession,
          chrom_label: Grch38Contigs.canonical_label(chrom) || chrom,
          pos: pos, end_pos: end_pos,
          ref: ref, alt: alt, allele_hash: hash,
          variant_class: classify_variant(ref, alt, info["SVTYPE"]), created_at: now
        },
        run_variant: qc.merge(multi_allelic: multi, original_key: original_key,
                            extra: info.except(VcfNormalizer::OLD_REC_TAG)),
        annotation: nil,
        calls: sample_calls(sample_fields, k, accession, pos)
      }
    end
  end

  # GRCh38's pseudoautosomal regions, where a male carries two copies of X and Y
  # sequence and is diploid like anyone else.
  PAR = {
    "NC_000023.11" => [ 10_001..2_781_479, 155_701_383..156_030_895 ],
    "NC_000024.10" => [ 10_001..2_781_479, 56_887_903..57_217_415 ]
  }.freeze

  # A male sample's call outside the PARs of X or Y, where he has one copy.
  def haploid_site?(ordinal, accession, pos)
    return false unless @male_ordinals&.include?(ordinal)
    regions = PAR[accession] or return false
    regions.none? { |range| range.cover?(pos) }
  end

  def sample_calls(sample_fields, alt_index, accession = nil, pos = nil)
    # chrM has no zygosity, and callers still write one. Mitochondria are present
    # in hundreds of copies per cell and a variant occupies some fraction of them
    # (heteroplasmy), so a caller emitting `0/1` is describing a diploid model that
    # does not apply — a 4% heteroplasmy and a true heterozygote both arrive as
    # "het". Recorded as nil rather than as a lie: the raw GT is kept in
    # `genotype`, and `vaf` is the heteroplasmy fraction, which is the measurement
    # that actually means something here (E9).
    mito = accession == Grch38Contigs::MITOCHONDRIAL_ACCESSION

    sample_fields.each_with_index.map do |f, ordinal|
      gt = f["GT"]
      ad = split_ad(f["AD"])
      zygosity = mito ? nil : alt_zygosity(gt, alt_index)
      if zygosity == VariantCall::HOM_ALT && haploid_site?(ordinal, accession, pos)
        # DRAGEN writes a male's X as haploid (`1`); GATK and DeepVariant write it
        # as diploid (`1/1`) unless told his sex. One copy carrying the allele is
        # hemizygous either way, and the X-linked label rests on that.
        zygosity = VariantCall::HEMI
        @counters["hemizygous_from_diploid"] += 1
      end
      {
        ordinal: ordinal,
        genotype: gt,
        zygosity: zygosity,
        phased: gt.to_s.include?("|"),
        # MIN_DP when there is no DP: a gVCF's reference block carries only the
        # lowest depth across the block (DeepVariant), which is what a parent's
        # merged 0/0 at the proband's variant inherits. It is a floor, so a
        # confident hom-ref resting on it is never overstated.
        depth: to_i(f["DP"]) || to_i(f["MIN_DP"]),
        genotype_quality: to_i(f["GQ"]),
        allele_depth_ref: ad[0],
        allele_depth_alt: ad[alt_index],
        vaf: to_f(f["VAF"]) || to_f(f["AF"]) || vaf_from(ad, alt_index),
        phred_likelihoods: f["PL"],
        phase_set: f["PS"],
        # Normalization's mark on a no-call it read as reference: the person's own
        # copy-number file covers the whole event with a copy-neutral segment
        # (vcf_normalize._fill_reference_segments). A segment has no read depth
        # or genotype quality, so the flag is what makes it a confident call.
        format_fields: f["EUGLID_REF"] == "1" ? { "EUGLID_REF" => 1 } : {}
      }
    end
  end

  # Per-ALT zygosity so a split multi-allelic call is correct, and a parent's 0/0 at
  # this allele reads as hom_ref (not absent). "." => missing (a no-call, never
  # hom_ref — the distinction the de novo guard depends on).
  #
  # A half-called genotype (`./1`, `./0`) is not haploid. DRAGEN writes `./1`
  # for a copy-number gain, whose second allele it cannot say, and read as
  # haploid it became HEMI on an autosome; `./0` became HOM_REF, a confident
  # absence the de novo guard would have accepted from a parent with one allele
  # uncalled. One carried allele is a carrier (HET); no carried allele is
  # MISSING, never hom-ref.
  def alt_zygosity(gt, k)
    return VariantCall::MISSING if gt.nil? || gt.strip.empty?
    alleles = gt.tr("|", "/").split("/")
    called  = alleles.reject { |a| a == "." }
    return VariantCall::MISSING if called.empty?
    count = called.count { |a| a == k.to_s }
    if alleles.size == 1                       # haploid (chrX/Y male, mito)
      return count == 1 ? VariantCall::HEMI : VariantCall::HOM_REF
    end
    if called.size < alleles.size              # half-called: ./1, ./0
      return count.positive? ? VariantCall::HET : VariantCall::MISSING
    end
    return VariantCall::HOM_REF if count.zero?
    return VariantCall::HOM_ALT if count == called.size
    VariantCall::HET
  end

  # Every mapped INFO field, present as nil where the record does not carry it.
  #
  # The keys must not vary row to row. `insert_all` requires a uniform key set
  # across the batch and raises "All objects being inserted must have the same
  # keys" otherwise — partway through, after the alleles are already written. A
  # caller emitting VQSLOD on recalibrated sites and not on others, or MQRankSum
  # only where there are reads on both alleles, is enough to trigger it, and GATK
  # does both.
  #
  # This went unseen because the only VCFs the pipeline had been run on were GIAB
  # benchmark releases, which carry *none* of these fields — so `qc` was always
  # exactly two keys and could not vary. The first real GATK callset ingested
  # (1000 Genomes high-coverage, chr21) failed on record one of a later batch.
  #
  # nil here does not weaken the availability contract: `computed_available_fields`
  # reads the header's INFO ids, not this hash, so a field the file declares stays
  # declared whether or not a given row carries a value for it.
  def site_qc_from(cols, info)
    qc = { filter_status: presence(cols[FILTER]), qual: to_f(cols[QUAL]) }
    INFO_FIELDS.each do |info_key, field|
      qc[field.to_sym] =
        info.key?(info_key) ? cast(info[info_key].to_s, INFO_TYPES[field]) : nil
    end
    qc
  end

  # `OLD_REC=chr1|1000100|GCG|G,GC|1` — bcftools' record of what a row looked like
  # before it was split and left-aligned. The fourth field is the *original* ALT
  # list, so a comma in it is the multi-allelic answer; the trailing index says
  # which ALT this row became and is not needed here.
  #
  # Returns nil for anything unparseable rather than guessing: a malformed tag
  # should fall back to reading the row, not assert something about the original.
  def parse_old_rec(value)
    return nil unless value.is_a?(String)
    chrom, pos, ref, alts = value.split("|", 5)
    return nil if chrom.blank? || pos.blank? || ref.blank? || alts.blank?

    { key: "#{chrom}:#{pos}:#{ref}:#{alts}", multi_allelic: alts.include?(",") }
  end

  def parse_info(info)
    return {} if info.nil? || info == "."
    info.split(";").each_with_object({}) do |kv, h|
      key, val = kv.split("=", 2)
      h[key] = val.nil? ? true : val
    end
  end

  def split_ad(ad)
    return [] if ad.nil? || ad == "."
    ad.split(",").map { |x| to_i(x) }
  end

  # The published cascade filters on the ref:alt read ratio, and most callers do
  # not write a VAF or AF FORMAT field — GIAB writes neither. But every one of
  # them writes AD, which is the same measurement one division away, so the
  # predicate was unevaluable over data that contained the answer.
  #
  # Denominator is the summed AD rather than DP: DP counts reads at the site
  # including ones supporting neither allele, so DP-based VAF understates the
  # ratio exactly where filtering on it matters. A site with no reads at all
  # yields nil, not a division by zero and not a spurious 0.0 — no reads is no
  # measurement.
  def vaf_from(ad, alt_index)
    alt = ad[alt_index]
    return nil if alt.nil?

    total = ad.compact.sum
    return nil if total.zero?

    (alt.to_f / total).round(6)
  end

  def variant_end(pos, ref, alt, info) = self.class.variant_end(pos, ref, alt, info)

  # The last base an allele covers: INFO/END for a symbolic allele or breakend,
  # else the longer of REF and ALT. Public so SourcePositionBackfill keys a
  # record exactly as the ingest keyed it.
  def self.variant_end(pos, ref, alt, info)
    explicit = Integer(info["END"], exception: false)
    return explicit if explicit && (alt.start_with?("<") || alt.include?("[") || alt.include?("]"))
    pos + [ ref.length, alt.length ].max - 1
  end

  def to_i(v) = (v.nil? || v == "." ? nil : Integer(v, exception: false))
  def to_f(v) = (v.nil? || v == "." ? nil : Float(v, exception: false))
  def presence(v) = (v.nil? || v.strip.empty? || v == "." ? nil : v.strip)
end
