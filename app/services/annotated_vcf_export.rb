require "open3"
require "tmpdir"

# A human run as an annotated VCF: bgzipped, tabix-indexed, the run's own records
# with EUGLID's answers in INFO and the receipt in the header (X7).
#
# The eTables are the published shapes; this is the shape every other tool reads.
# The other-eukaryote pipeline already hands back an annotated, indexed VCF, and
# a human run that could only leave as TSV could not be loaded into IGV, filtered
# with bcftools or compared with another annotator's output.
#
# **The records are the file that was analysed.** The normalized single-sample
# VCF or the merged trio (`jobs.genome_file_path`) is split to one ALT per record,
# as the ingester split it, and each allele of the exported scope gains its INFO
# fields. Genotypes and the submitter's own INFO are kept as they were. A record
# the scope does not include is left out, not exported bare.
#
# **The suggestion and the reviewer's call are separate fields**, as they are
# separate columns in the eTables, so a reader can never take one for the other.
#
# Built by AnnotatedVcfExportJob and kept beside the job's other files, keyed by
# what could change the answer: the run's stage receipts (every stage rewrites
# them) and its assessments. A new assessment, or a stage re-run, makes the next
# request build a fresh file.
class AnnotatedVcfExport
  class Unavailable < StandardError; end

  # Bumped when the fields or their encoding change, so a cached file built by
  # older code is rebuilt rather than served.
  FORMAT_VERSION = 3

  SCOPES = %w[candidates all].freeze

  # [INFO key, Number, Type, Description]. Prefixed so nothing collides with the
  # submitter's own INFO, which is kept.
  INFO_FIELDS = [
    [ "EUGLID", "0", "Flag", "A variant of the exported EUGLID analysis run" ],
    [ "EUGLID_CLASS", "1", "String",
      "Suggested classification: ACMG/AMP for a sequence variant, the ClinGen CNV standard for a copy-number call. " \
      "A suggestion for a reviewer, not a clinical classification" ],
    [ "EUGLID_FRAMEWORK", "1", "String", "Which framework EUGLID_CLASS comes from: acmg or clingen_cnv" ],
    [ "EUGLID_CRITERIA", ".", "String",
      "Suggested ACMG/AMP criteria in ClinGen strength notation (PVS1_Moderate), or the ClinGen CNV sections that scored" ],
    [ "EUGLID_CNV_SCORE", "1", "Float", "ClinGen CNV score (Riggs et al. 2020)" ],
    [ "EUGLID_CLINVAR_AGREES", "1", "String",
      "Whether ClinVar's call (pathogenic or benign side, at one review star or more) is on the suggestion's side: yes or no" ],
    [ "EUGLID_REVIEWED_CLASS", "1", "String",
      "The class a reviewer recorded. Absent when nobody has assessed the variant; never the suggestion" ],
    [ "EUGLID_REVIEWED_CRITERIA", ".", "String", "The criteria the reviewer recorded" ],
    [ "EUGLID_INHERITANCE", "1", "String", "Inheritance derived from the trio's genotypes" ],
    [ "EUGLID_PASS", "1", "String", "First cascade pass that surfaced the variant, as template:ordinal" ],
    [ "EUGLID_GENE", "1", "String", "Gene symbol (ANNOVAR, refGene)" ],
    [ "EUGLID_CONSEQUENCE", "1", "String", "ANNOVAR consequence: the exonic effect, else the region" ],
    [ "EUGLID_HGVSC", "1", "String", "HGVS c. on the transcript VEP picked (MANE Select where the gene has one)" ],
    [ "EUGLID_HGVSP", "1", "String", "HGVS p. on the same transcript" ],
    [ "EUGLID_MANE", "1", "String", "MANE Select transcript, where VEP picked it" ],
    [ "EUGLID_CLINVAR_SIG", "1", "String", "ClinVar germline classification" ],
    [ "EUGLID_CLINVAR_STARS", "1", "Integer", "ClinVar review stars" ],
    [ "EUGLID_CLINVAR_ID", "1", "String", "ClinVar variation id" ],
    [ "EUGLID_GNOMAD_EXOME_AF", "1", "Float", "gnomAD exomes allele frequency" ],
    [ "EUGLID_GNOMAD_GENOME_AF", "1", "Float", "gnomAD genomes allele frequency" ],
    [ "EUGLID_GNOMAD_GRPMAX_AF", "1", "Float", "Highest genetic-ancestry-group frequency in gnomAD exomes or genomes" ],
    [ "EUGLID_GNOMAD_NHOMALT", "1", "Integer", "Homozygotes in gnomAD exomes and genomes together" ],
    [ "EUGLID_CADD_PHRED", "1", "Float", "CADD phred score (dbNSFP)" ],
    [ "EUGLID_REVEL", "1", "Float", "REVEL score (dbNSFP)" ],
    [ "EUGLID_ALPHAMISSENSE", "1", "Float", "AlphaMissense score (dbNSFP)" ],
    [ "EUGLID_SPLICEAI", "1", "Float", "SpliceAI maximum delta score, precomputed and masked" ],
    [ "EUGLID_EXOMISER_RANK", "1", "Integer",
      "Exomiser's rank of the variant's gene against the patient's phenotype, among the run's candidates" ],
    [ "EUGLID_EXOMISER_SCORE", "1", "Float", "Exomiser combined score of that gene" ],
    [ "EUGLID_EXOMISER_MOI", "1", "String", "Mode of inheritance Exomiser ranked the gene under" ]
  ].freeze

  def self.for(run, scope:) = new(run, scope: scope)

  def initialize(run, scope: "candidates")
    @run = run
    @scope = SCOPES.include?(scope.to_s) ? scope.to_s : "candidates"
  end

  attr_reader :run, :scope

  def path = File.join(directory, "#{stem}.vcf.gz")
  def index_path = "#{path}.tbi"
  def filename = "euglid_run#{run.id}_#{scope}.annotated.vcf.gz"

  def ready?
    File.file?(path) && File.file?(index_path) && stamp == fingerprint
  end

  # The VCF the run was ingested from, or a refusal that says why there is none.
  def source_vcf
    if run.annotation_provider != AnalysisRun::PROVIDER_NATIVE
      raise Unavailable, "this run was submitted as an annotated table, not a VCF, so there " \
                         "are no VCF records to annotate; export an eTable instead"
    end
    source = run.job ? JobArtifacts.locate(run.job.genome_file_path, run.job).to_s : ""
    unless source.end_with?(".vcf.gz") && File.file?(source) && File.file?("#{source}.tbi")
      raise Unavailable, "the normalized VCF this run was ingested from is no longer on disk"
    end
    source
  end

  # Queued once: a second request while a build is running finds the marker.
  def enqueue!
    source_vcf
    return :ready if ready?
    return :building if building?

    FileUtils.mkdir_p(directory)
    File.write(marker_path, Time.current.utc.iso8601)
    AnnotatedVcfExportJob.perform_async(run.id, scope)
    :building
  end

  def building?
    File.file?(marker_path) && File.mtime(marker_path) > 6.hours.ago
  end

  def build!
    source = source_vcf
    FileUtils.mkdir_p(directory)
    Dir.mktmpdir("annotated-vcf", directory) do |work|
      contigs = vcf_contigs(source)
      annotations = File.join(work, "annotations.tsv")
      count = write_annotations(annotations, contigs)
      run!(sort_command(annotations, work))
      # The scope's positions, read from the plain table: BGZF is a series of gzip
      # members and Ruby's GzipReader stops after the first.
      regions = File.join(work, "regions.tsv")
      write_regions("#{annotations}.sorted", regions)
      run!([ HtslibTools.bgzip, "-f", "#{annotations}.sorted" ])
      tabix_input = "#{annotations}.sorted.gz"
      run!([ HtslibTools.tabix, "-f", "-s", "1", "-b", "2", "-e", "2", tabix_input ])

      header = File.join(work, "header.txt")
      File.write(header, header_lines(count).join("\n") + "\n")
      output = File.join(work, "out.vcf.gz")
      pipeline!(source, tabix_input, regions, header, output, work)
      run!([ HtslibTools.tabix, "-f", "-p", "vcf", output ])

      File.rename(output, path)
      File.rename("#{output}.tbi", index_path)
    end
    File.write(stamp_path, fingerprint)
    path
  ensure
    FileUtils.rm_f(marker_path)
  end

  # What a cached file has to match. Every stage rewrites the run's receipts, so
  # their digest moves whenever an annotation could have; assessments are recorded
  # outside the stages and are counted separately.
  def fingerprint
    assessments = VariantAssessment.where(analysis_run_id: run.id)
    Digest::SHA256.hexdigest([
      FORMAT_VERSION, run.id, scope, Digest::SHA256.hexdigest(run.tool_versions.to_json),
      assessments.count, assessments.maximum(:id)
    ].join("|"))
  end

  private

  def directory
    base = JobArtifacts.upload_dir(run.job) || File.dirname(run.job.genome_file_path.to_s)
    File.join(base, "exports")
  end

  def stem = "run#{run.id}_#{scope}.annotated"
  def stamp_path = File.join(directory, "#{stem}.fingerprint")
  def marker_path = File.join(directory, "#{stem}.building")

  def stamp
    File.file?(stamp_path) ? File.read(stamp_path).strip : nil
  end

  # canonical label => the contig name the VCF itself uses, so a file written with
  # `7` gets `7` in the annotation table and not `chr7`.
  def vcf_contigs(source)
    out, status = Open3.capture2(HtslibTools.bcftools, "view", "-h", source)
    raise Unavailable, "bcftools could not read the VCF header" unless status.success?

    out.each_line.filter_map do |line|
      id = line[/\A##contig=<ID=([^,>]+)/, 1]
      next unless id

      [ Grch38Contigs.canonical_label(id) || id, id ]
    end.to_h
  end

  def write_annotations(path, contigs)
    count = 0
    File.open(path, "w") do |io|
      each_batch do |run_variants, payloads, assessments|
        run_variants.each do |run_variant|
          allele = run_variant.allele
          chrom = contigs[Grch38Contigs.canonical_label(allele.chrom_label) || allele.chrom_label]
          next if chrom.nil?

          values = info_values(run_variant, payloads[allele.id] || {}, assessments[allele.id])
          io.puts([ chrom, allele.pos, allele.ref, allele.alt, *values ].join("\t"))
          count += 1
        end
      end
    end
    count
  end

  def each_batch
    base = run.run_variants.includes(:allele)
    base = base.surfaced if scope == "candidates"
    base.find_in_batches(batch_size: 5_000) do |batch|
      ids = batch.map(&:allele_id)
      payloads = RunPayloads.fetch(run, ids, source_key: source_key)
      assessments = VariantAssessment.current.where(analysis_run_id: run.id, allele_id: ids)
                                     .order(:asserted_at).index_by(&:allele_id)
      yield batch, payloads, assessments
    end
  end

  def source_key
    run.annotation_provider == AnalysisRun::PROVIDER_NATIVE ? AlleleAnnotation::NATIVE_SOURCE
                                                            : run.annotation_profile&.key
  end

  # One value per INFO_FIELDS entry, in order; "." where there is nothing.
  def info_values(run_variant, payload, assessment)
    framework, classification, criteria, score =
      if payload["acmg_classification"].present?
        [ "acmg", payload["acmg_classification"],
          Array(payload["acmg_criteria"]).map { |code| criterion_label(code, payload.dig("acmg_evidence", code, "strength")) },
          nil ]
      elsif payload["cnv_classification"].present?
        [ "clingen_cnv", payload["cnv_classification"], Hash(payload["cnv_score_sections"]).keys, payload["cnv_score"] ]
      else
        [ nil, nil, [], nil ]
      end
    comparison = payload["acmg_clinvar_comparison"]
    agrees = comparison.is_a?(Hash) && !comparison["agrees"].nil? ? (comparison["agrees"] ? "yes" : "no") : nil
    grpmax = [ payload["gnomad_exome_af_grpmax"], payload["gnomad_genome_af_grpmax"] ]
             .filter_map { |v| Float(v, exception: false) }.max
    homozygotes = %w[gnomad_exome_nhomalt gnomad_genome_nhomalt]
                  .filter_map { |k| Integer(payload[k], exception: false) }
    pass = run_variant.first_pass_ordinal &&
           [ run_variant.first_pass_template, run_variant.first_pass_ordinal ].compact.join(":")

    [
      "1",
      classification, framework, list(criteria), score,
      agrees,
      assessment&.classification, list(assessment&.criteria),
      run_variant.inheritance, pass,
      payload["gene_symbol"], payload["effect"].presence || payload["typeseq"],
      payload["vep_hgvsc"], payload["vep_hgvsp"], payload["vep_mane_select"],
      payload["clinvar_germline_classification"].presence || payload["clinvar_clnsig"],
      payload["clinvar_review_stars"], payload["clinvar_variation_id"],
      payload["gnomad_exome_all"], payload["gnomad_genome_all"], grpmax,
      (homozygotes.sum if homozygotes.any?),
      payload["cadd_phred"], payload["revel_score"], payload["alphamissense_score"],
      payload["spliceai_ds_max"],
      payload["exomiser_rank"], payload["exomiser_score"], payload["exomiser_moi"]
    ].map { |value| encode(value) }
  end

  LETTER_STRENGTH = { "PVS" => "very_strong", "PS" => "strong", "PM" => "moderate", "PP" => "supporting",
                      "BA" => "very_strong", "BS" => "strong", "BP" => "supporting" }.freeze
  STRENGTH_SUFFIX = { "very_strong" => "VeryStrong", "strong" => "Strong",
                      "moderate" => "Moderate", "supporting" => "Supporting" }.freeze

  # The same notation the results table shows (candidateEvidence.criterionLabel).
  def criterion_label(code, strength)
    letters = code.to_s[/\A(PVS|PS|PM|PP|BA|BS|BP)/, 1]
    return code if letters.nil? || strength.blank? || LETTER_STRENGTH[letters] == strength

    "#{code}_#{STRENGTH_SUFFIX.fetch(strength, strength)}"
  end

  def list(values)
    items = Array(values).map(&:to_s).reject(&:empty?)
    items.empty? ? nil : items
  end

  # VCF 4.3 percent-encoding for the characters an INFO value may not carry, and
  # comma-joined lists for Number=. fields. A colon is reserved only in FORMAT
  # fields, so HGVS keeps its own.
  ENCODE = /[%;=,\s]/

  def encode(value)
    return "." if value.nil? || value == ""
    return value.map { |item| encode(item) }.join(",") if value.is_a?(Array)

    text = value.is_a?(Float) ? format("%.6g", value) : value.to_s
    text.gsub(ENCODE) { |char| format("%%%02X", char.ord) }
  end

  def write_regions(sorted, regions)
    last = nil
    File.open(regions, "w") do |out|
      File.foreach(sorted) do |line|
        position = line.split("\t", 3).first(2).join("\t")
        out.puts(position) unless position == last
        last = position
      end
    end
  end

  def sort_command(path, work)
    [ "sort", "-t", "\t", "-k1,1", "-k2,2n", "-T", work, "-o", "#{path}.sorted", path ]
  end

  def header_lines(count)
    receipt = EtableExport.new(run, scope: scope).run_receipt(rows: count, assessed: assessed_count)
    INFO_FIELDS.map do |key, number, type, description|
      "##INFO=<ID=#{key},Number=#{number},Type=#{type},Description=\"#{description.tr('"', "'")}\">"
    end + [
      "##EUGLIDResearchUse=#{VariantResearchUse::HUMAN}",
      "##EUGLIDTerms=#{VariantResearchUse::TERMS}",
      "##EUGLID_export=<run=#{run.id},job=#{run.job.job_id},scope=#{scope},format_version=#{FORMAT_VERSION}>",
      "##EUGLID_receipt=#{JSON.generate(receipt)}"
    ]
  end

  def assessed_count
    VariantAssessment.current.where(analysis_run_id: run.id).distinct.count(:allele_id)
  end

  # Split to one ALT per record as the ingester did, restrict to the scope's
  # positions, attach the fields, and keep only the records that gained them.
  def pipeline!(source, annotations, regions, header, output, work)
    columns = (%w[CHROM POS REF ALT] + INFO_FIELDS.map { |key, *| "INFO/#{key}" }).join(",")
    input = source
    if scope == "candidates"
      input = File.join(work, "scope.bcf")
      run!([ HtslibTools.bcftools, "view", "-R", regions, "-Ob", "-o", input, source ])
    end
    split = File.join(work, "split.bcf")
    run!([ HtslibTools.bcftools, "norm", "-m", "-any", "-Ob", "-o", split, input ])
    annotated = File.join(work, "annotated.bcf")
    run!([ HtslibTools.bcftools, "annotate", "-a", annotations, "-h", header, "-c", columns,
           "-Ob", "-o", annotated, split ])
    run!([ HtslibTools.bcftools, "view", "-i", "INFO/EUGLID=1", "-Oz", "-o", output, annotated ])
  end

  def run!(command)
    _out, err, status = Open3.capture3(*command)
    return if status.success?

    raise "#{File.basename(command.first)} failed (exit #{status.exitstatus}): #{err.to_s.lines.last(3).join.strip}"
  end
end
