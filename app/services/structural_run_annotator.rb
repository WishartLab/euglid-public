# Structural variants read by AnnotSV and repeat expansions read by stranger
# (bioservice/tools/structural.py; docs/VARIANT_PIPELINE.md, "Structural variants
# and repeat expansions").
#
# The run's copy-number, SV and repeat records load (§4). EUGLID's structural
# source and ClinGen CNV scorer read deletions and duplications; nothing said
# where an insertion, inversion or breakend falls, or how long a repeat is.
# AnnotSV gives every SV the genes it touches, where in each it falls and what
# each causes, and the known SVs of its kind it matches; stranger says whether
# each repeat in the proband is normal, a pre-mutation or a full mutation. This
# stage writes both answers onto the alleles, as given.
#
# AnnotSV ranks deletions and duplications only, the records EUGLID's own scorer
# reads, so its class is a second opinion: no classification filter, badge or
# cascade reads it. Its ranking of a breakend is withheld by the bioservice (a
# breakend pair is not a copy-number observation). The genes every SV touches —
# for anything but a deletion or duplication, the genes its breakpoints fall
# in — go into `sv_gene_symbols`, which gene panels, search and the phenotype
# matcher read beside `gene_symbol` and `cnv_gene_symbols`; a deletion's genes
# under both keys are one gene to every reader, which takes the union.
#
# A repeat stranger calls a pre-mutation or full mutation joins the candidate
# list if no pass surfaced it, stamped `structural`, so the stages after this
# one enrich it. AnnotSV's class surfaces nothing: on NA12878, a healthy genome,
# its likely pathogenic deletions included one carried by 40.8% of people, and
# EUGLID's own scorer already decides the cascade for copy-number calls.
class StructuralRunAnnotator < RunAnnotator
  FIELDS = %w[
    annotsv_sv_type annotsv_breakend annotsv_class annotsv_acmg_class annotsv_score annotsv_criteria
    annotsv_gene_count annotsv_genes_whole annotsv_genes annotsv_pathogenic annotsv_benign sv_gene_symbols
    str_status str_normal_max str_pathologic_min str_disease str_inheritance str_locus
    str_repeat_unit str_repeat_units str_source str_source_id
  ].freeze
  TEMPLATE = "structural".freeze
  SURFACED_STATUSES = %w[pre_mutation full_mutation].freeze
  WORK_DIR = "structural".freeze

  def annotate!
    started = Time.current
    samples = run.samples.order(:ordinal).to_a
    proband = samples.find { |sample| sample.pedigree_role == Sample::PROBAND } || (samples.first if samples.one?)
    raise PreflightError, "run #{run.id} names no proband among its #{samples.size} samples" unless proband

    answer = BioServiceClient.structural(vcf_path: source_vcf, work_dir: work_directory, proband: proband.name)
    raise PreflightError, answer["error"].presence || "the structural analysis did not run" unless answer["success"]

    readings = File.foreach(answer.fetch("results_path")).filter_map { |line| JSON.parse(line) if line.strip.present? }
    alleles = VariantIdentity.allele_ids(run, readings.map { |reading| reading["id"] })
    patches = readings.each_with_object({}) do |reading, out|
      allele_id = alleles[reading["id"]] or next
      out[allele_id] = patch_for(reading)
    end
    retract_run_fields!(FIELDS)
    writer.merge!(patches)
    surfaced = surface!(patches)
    publish_available_fields!(FIELDS)

    receipt(processed: readings.size, matched: patches.size, fields: FIELDS, started: started,
            "storage" => "bioservice", "match_method" => "vcf_id", "surfaced" => surfaced,
            **answer["receipt"].to_h.slice("annotsv", "stranger"), "tool_seconds" => answer.dig("receipt", "seconds"))
  rescue BioServiceClient::Unavailable => e
    raise PreflightError, "the bioservice that runs AnnotSV and stranger could not be reached (#{e.message})"
  end

  def patch_for(reading)
    sv = reading["annotsv"] || {}
    repeat = reading["str"] || {}
    symbols = Array(sv["gene_symbols"])
    {
      "annotsv_sv_type" => sv["sv_type"], "annotsv_breakend" => (true if sv["breakend"]),
      "annotsv_class" => sv["class"], "annotsv_acmg_class" => sv["acmg_class"],
      "annotsv_score" => sv["score"], "annotsv_criteria" => sv["criteria"].presence,
      "annotsv_gene_count" => sv["gene_count"], "annotsv_genes_whole" => (sv["genes_whole"] if sv["genes_whole"].to_i.positive?),
      "annotsv_genes" => sv["genes"].presence,
      "annotsv_pathogenic" => sv["pathogenic"].presence, "annotsv_benign" => sv["benign"].presence,
      "sv_gene_symbols" => (symbols.join(";") if symbols.any?),
      "str_status" => repeat["status"], "str_normal_max" => repeat["normal_max"],
      "str_pathologic_min" => repeat["pathologic_min"], "str_disease" => repeat["disease"],
      "str_inheritance" => repeat["inheritance"], "str_locus" => repeat["locus"],
      "str_repeat_unit" => repeat["repeat_unit"], "str_repeat_units" => repeat["repeat_units"],
      "str_source" => repeat["source"], "str_source_id" => repeat["source_id"]
    }.compact
  end

  private

  # Clears this stage's earlier stamps, then stamps what it found that no pass
  # surfaced. A pass's claim stands, as between cascades (PassRunner).
  def surface!(patches)
    run.run_variants.where(first_pass_template: TEMPLATE).update_all(first_pass_ordinal: nil, first_pass_template: nil)
    found = patches.select { |_, patch| SURFACED_STATUSES.include?(patch["str_status"]) }.keys
    return 0 if found.empty?

    run.run_variants.where(allele_id: found, first_pass_ordinal: nil)
       .update_all(first_pass_ordinal: 1, first_pass_template: TEMPLATE)
  end

  def source_vcf
    AnnotatedVcfExport.for(run, scope: "candidates").source_vcf
  rescue AnnotatedVcfExport::Unavailable => e
    raise PreflightError, e.message
  end

  def work_directory
    base = JobArtifacts.upload_dir(run.job)
    raise PreflightError, "run #{run.id}'s job has no upload directory to work in" if base.blank?

    File.join(base, WORK_DIR).tap { |dir| FileUtils.mkdir_p(dir) }
  end
end
