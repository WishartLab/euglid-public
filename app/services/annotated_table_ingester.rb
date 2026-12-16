# Streams an external annotated variant table (TCAG TSV etc.) into the canonical
# schema — Producer B. No bioinformatics tools are involved (pure column mapping +
# bulk insert), so it runs in Rails, not the bioservice. Shared streaming/flush live
# in VariantTableIngester; this class owns profile resolution, the column plan, and
# turning one TSV row into a record.
class AnnotatedTableIngester < VariantTableIngester
  private

  def read_header_and_prepare!
    header = split_row(@io.gets.to_s.chomp)
    raise UnrecognizedFormat, "empty file" if header.empty?
    @profile = AnnotationProfile.resolve(header)
    raise UnrecognizedFormat, "no annotation profile matches this table's #{header.size} columns" unless @profile
    @source_key ||= @profile.key
    @plan = ColumnPlan.build(header, @profile)
    @run = create_run!
    @sample_id_by_ordinal = create_samples!(@run)
  end

  def create_run!
    roles = @plan.samples.map { |s| effective_role(s[:name], sample_count: @plan.samples.size) }
    design = StudyDesignResolver.resolve(sample_count: @plan.samples.size, roles: roles)

    AnalysisRun.create!(
      job: @job,
      assembly_accession: @assembly,
      annotation_provider: AnalysisRun::PROVIDER_EXTERNAL,
      annotation_profile: @profile,
      study_design: design,
      joint_called: resolved_joint_called(@plan.samples.size),
      variant_caller: nil,
      available_fields: @plan.available_fields,
      normalization_status: "n/a",
      pipeline_version: pipeline_version,
      # What the submitter said the patient has (F9/E3). Carried from the job
      # because it is typed into the upload form minutes before this run exists.
      phenotype_terms: submitted_phenotype_terms
    )
  end

  def create_samples!(run)
    map = {}
    @plan.samples.each do |s|
      role = effective_role(s[:name], sample_count: @plan.samples.size)
      sample = run.samples.create!(name: s[:name], ordinal: s[:ordinal],
                                   **sample_attributes(s[:name], role))
      map[s[:ordinal]] = sample.id
    end
    map
  end

  # A dosage class named by a table that carries no alleles. TCAG delivers CNVs
  # as a separate report from ERDS + CNVnator run on BAMs, and a copy-number call
  # has no REF and no ALT — it is a span and a direction. Rejecting those rows for
  # "missing locus" is why the published CNV methods had no ingest route at all.
  DOSAGE_ALT = {
    "del" => "<DEL>", "deletion" => "<DEL>", "loss" => "<DEL>", "<del>" => "<DEL>",
    "dup" => "<DUP>", "duplication" => "<DUP>", "gain" => "<DUP>", "<dup>" => "<DUP>"
  }.freeze

  def parse_row(row)
    chrom_raw = at(row, @plan.locus[:chrom])
    pos       = cast(at(row, @plan.locus[:pos]), "integer")
    ref       = at(row, @plan.locus[:ref]).to_s
    alt       = at(row, @plan.locus[:alt]).to_s
    hint      = at(row, @plan.locus[:variant_class_hint])
    if ref.empty? && alt.empty? && (symbolic = DOSAGE_ALT[hint.to_s.strip.downcase])
      # The VCF spelling for the same thing, so everything downstream — the
      # variant class, the allele hash, the CNV scorer's `cnv_kind` — sees one
      # representation regardless of whether the call arrived as a symbolic ALT or
      # as a row in a table. "N" is the placeholder an SV VCF uses for a base
      # nobody reported.
      ref = "N"
      alt = symbolic
    end
    return reject("missing locus") if chrom_raw.blank? || pos.nil? || ref.empty? || alt.empty?

    accession = Grch38Contigs.accession_for(chrom_raw)
    return reject("unrecognized contig #{chrom_raw.inspect}") if accession.nil?

    end_pos = cast(at(row, @plan.locus[:end_pos]), "integer") || (pos + [ ref.length, alt.length ].max - 1)
    vclass  = classify_variant(ref, alt, hint)
    hash    = Allele.canonical_hash(
      assembly_accession: @assembly, chromosome_accession: accession, pos: pos, ref: ref, alt: alt
    )

    [ {
      allele_hash: hash,
      allele: {
        assembly_accession: @assembly, chromosome_accession: accession,
        chrom_label: Grch38Contigs.canonical_label(chrom_raw) || chrom_raw,
        pos: pos, end_pos: end_pos, ref: ref, alt: alt,
        allele_hash: hash, variant_class: vclass, created_at: now
      },
      run_variant: run_variant_attrs(row),
      annotation: annotation_payload(row),
      calls: sample_calls(row)
    } ]
  end

  def run_variant_attrs(row)
    # No default. A table whose profile does not map MULTI_ALLELIC has not said the
    # site was single-allelic — it has said nothing, and `false` there is the same
    # invented answer the VCF path used to give (F1b). `!!` on a nil turned the
    # absence into a negative; the cast now only runs where a column supplied a
    # value, and nil survives as nil.
    attrs = { extra: {} }
    @plan.site_qc.each { |field, spec| attrs[field.to_sym] = cast(at(row, spec[:index]), spec[:type]) }
    @plan.derived.each { |field, spec| attrs[field.to_sym] = cast(at(row, spec[:index]), spec[:type]) }
    attrs[:multi_allelic] = !!attrs[:multi_allelic] if attrs.key?(:multi_allelic)
    @plan.extra_columns.each do |col, index|
      v = at(row, index)
      attrs[:extra][col] = v unless v.nil?
    end
    attrs
  end

  def annotation_payload(row)
    payload = {}
    @plan.annotation.each do |field, spec|
      v = cast(at(row, spec[:index]), spec[:type])
      payload[field] = v unless v.nil?
    end
    payload
  end

  def sample_calls(row)
    @plan.samples.map do |s|
      raw_gt = at(row, s[:fields].dig("genotype", :index))
      call = { ordinal: s[:ordinal], genotype: raw_gt, phased: phased?(row, s), format_fields: {} }
      s[:fields].each do |vc_field, spec|
        next if vc_field == "_phase_gt"
        val = cast(at(row, spec[:index]), spec[:type])
        if vc_field == "_extra"
          call[:format_fields][spec[:source]] = val unless val.nil?
        else
          call[vc_field.to_sym] = val
        end
      end
      derived = VariantCall.zygosity_from_gt(raw_gt)
      call[:zygosity] = derived || normalize_zygosity(call[:zygosity])
      call
    end
  end

  # `false`, never nil, when the table carries nothing to read it from. A
  # copy-number report has neither a PhaseGT column nor a genotype string, and
  # `variant_calls.phased` is NOT NULL — so the nil this returned aborted the
  # whole ingest on the first row. Unphased is also the correct answer: a table
  # that says nothing about phase has not phased anything.
  def phased?(row, sample)
    idx = sample[:phase_gt_index]
    gt  = idx && at(row, idx)
    return true if gt&.include?("|")
    raw = sample[:fields].dig("genotype", :index)
    !!(raw && at(row, raw).to_s.include?("|"))
  end

  def normalize_zygosity(value)
    case value.to_s.downcase
    when "het", "heterozygous"                     then VariantCall::HET
    when "hom", "hom-alt", "homozygous", "hom_alt" then VariantCall::HOM_ALT
    when "ref", "hom-ref", "hom_ref"               then VariantCall::HOM_REF
    when "hemi", "hemizygous"                       then VariantCall::HEMI
    end
  end

  # Precomputes the column index of every mapped field so the hot loop is array
  # indexing, not column-name hashing.
  class ColumnPlan
    attr_reader :locus, :site_qc, :derived, :annotation, :samples, :extra_columns, :available_fields

    def self.build(header, profile)
      new(header, profile).tap(&:build!)
    end

    def initialize(header, profile)
      @header = header
      @columns = profile.mapping["columns"] || {}
      @sample_fields = profile.mapping["sample_fields"] || {}
      @sample_re = Regexp.new(profile.mapping["sample_column_pattern"]) if profile.mapping["sample_column_pattern"]
      @locus = {}
      @site_qc = {}
      @derived = {}
      @annotation = {}
      @extra_columns = {}
      @sample_accum = {}
      @available_fields = []
    end

    def build!
      @header.each_with_index do |col, index|
        col = col.to_s.strip
        next if col.empty?
        if (m = @sample_re&.match(col))
          add_sample_field(m[:sample], m[:field], index, col)
        elsif (spec = @columns[col])
          add_mapped(spec, index)
        else
          @extra_columns[col] = index
        end
      end
      @samples = finalize_samples
      @available_fields.uniq!
      self
    end

    private

    def add_mapped(spec, index)
      field = spec["field"]
      entry = { index: index, type: spec["type"] }
      case spec["role"]
      when AnnotationProfile::ROLE_LOCUS      then @locus[field.to_sym] = index
      when AnnotationProfile::ROLE_SITE_QC    then @site_qc[field] = entry
      when AnnotationProfile::ROLE_DERIVED    then @derived[field] = entry
      when AnnotationProfile::ROLE_ANNOTATION then @annotation[field] = entry
      end
      @available_fields << field unless spec["role"] == AnnotationProfile::ROLE_LOCUS
    end

    def add_sample_field(sample, suffix, index, source_col)
      spec = @sample_fields[suffix] || { "field" => "_extra" }
      vc_field = spec["field"]
      block = (@sample_accum[sample] ||= { name: sample, fields: {}, phase_gt_index: nil })
      if vc_field == "_phase_gt"
        block[:phase_gt_index] = index
      else
        block[:fields][vc_field] = { index: index, type: spec["type"], source: source_col }
      end
      @available_fields << vc_field unless vc_field.start_with?("_")
    end

    def finalize_samples
      @sample_accum.values.each_with_index.map { |block, i| block.merge(ordinal: i) }
    end
  end
end
