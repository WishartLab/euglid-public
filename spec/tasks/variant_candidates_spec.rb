require "rails_helper"
require "rake"
require "stringio"

# The reader at the end of the pipeline. It went blind the moment ACMG learned to
# decline copy-number calls: it selected on `acmg_classification`, a CNV run has
# none by design, so a run whose cascade had surfaced eleven candidates printed
# "no alleles carry ACMG evidence — run annotate_local first" at someone who had
# just run annotate_local twice.
RSpec.describe "variants:candidates" do
  before(:all) do
    Rails.application.load_tasks unless Rake::Task.task_defined?("variants:candidates")
  end

  let(:job) { Job.create!(job_type: :vcf_file, status: :running) }
  let(:run) do
    AnalysisRun.create!(
      job: job, assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
      annotation_provider: AnalysisRun::PROVIDER_NATIVE, study_design: AnalysisRun::SINGLETON
    )
  end

  def annotated(pos, payload, variant_class: Allele::DEL)
    allele = Allele.create!(
      assembly_accession: run.assembly_accession, chromosome_accession: "NC_000002.12",
      chrom_label: "chr2", pos: pos, end_pos: pos + 9_999, ref: "N", alt: "<DEL>",
      variant_class: variant_class,
      allele_hash: Allele.canonical_hash(
        assembly_accession: run.assembly_accession, chromosome_accession: "NC_000002.12",
        pos: pos, ref: "N", alt: "<DEL>"
      )
    )
    RunVariant.create!(analysis_run: run, allele: allele, first_pass_ordinal: 1)
    AlleleAnnotationWriter.new(run).merge!({ allele.id => payload })
    allele
  end

  def invoke(env = {})
    env.each { |k, v| ENV[k.to_s] = v.to_s }
    task = Rake::Task["variants:candidates"]
    task.reenable
    out = StringIO.new
    $stdout = out
    task.invoke
    out.string
  ensure
    $stdout = STDOUT
    env.each_key { |k| ENV.delete(k.to_s) }
  end

  it "lists a copy-number call scored by ClinGen, which carries no ACMG classification" do
    annotated(100_000, {
      "cnv_kind" => "loss", "cnv_gene_symbols" => "ANKRD11", "cnv_score" => 0.95,
      "cnv_classification" => "likely_pathogenic",
      "cnv_score_sections" => { "2A" => { "points" => 0.9, "why" => "overlaps an HI region" } },
      "acmg_not_evaluated" => { "ACMG/AMP" => "copy-number call" }
    })

    output = invoke(RUN: run.id)

    expect(output).to include("1 candidate in run ##{run.id}")
    expect(output).to include("ANKRD11", "likely_pathogenic", "ClinGen CNV 0.95")
    expect(output).to include("2A", "overlaps an HI region")
  end

  # The two frameworks coexist in one run and each allele belongs to exactly one.
  it "lists an ACMG-scored sequence variant alongside it" do
    annotated(100_000, { "cnv_kind" => "loss", "cnv_classification" => "pathogenic",
                         "cnv_score" => 1.2 })
    annotated(200_000, { "gene_symbol" => "SCN2A", "acmg_classification" => "pathogenic",
                         "acmg_criteria" => [ "PVS1" ],
                         "acmg_evidence" => { "PVS1" => { "why" => "nonsense" } } },
              variant_class: Allele::SNV)

    output = invoke(RUN: run.id)

    expect(output).to include("2 candidates")
    expect(output).to include("SCN2A", "PVS1", "nonsense")
  end

  # A CNV must not be printed under an empty ACMG criteria line: blank there reads
  # as "assessed, found nothing", the opposite of what happened.
  it "does not print an empty criteria line under a copy-number call" do
    annotated(100_000, { "cnv_kind" => "loss", "cnv_classification" => "uncertain_significance",
                         "cnv_score" => 0.0, "cnv_gene_symbols" => "FOO",
                         "cnv_score_sections" => { "1A" => { "points" => 0.0,
                                                             "why" => "overlaps 1 gene" } } })

    output = invoke(RUN: run.id)

    expect(output).to include("1A", "overlaps 1 gene")
    expect(output).not_to match(/FOO.*\n\s*\n/)
  end

  # Three deletions sharing a start position printed as three identical lines.
  # chr11:1255550 had exactly that — 236 bp, 118 bp, and a third call.
  it "distinguishes two calls at the same position" do
    %w[236 118].each_with_index do |len, i|
      allele = Allele.create!(
        assembly_accession: run.assembly_accession, chromosome_accession: "NC_000002.12",
        chrom_label: "chr2", pos: 700_000, end_pos: 700_000 + len.to_i, ref: "N",
        alt: "<DEL#{i}>", variant_class: Allele::DEL,
        allele_hash: Allele.canonical_hash(
          assembly_accession: run.assembly_accession, chromosome_accession: "NC_000002.12",
          pos: 700_000, ref: "N", alt: "<DEL#{i}>"
        )
      )
      RunVariant.create!(analysis_run: run, allele: allele, first_pass_ordinal: 1)
      AlleleAnnotationWriter.new(run).merge!({ allele.id => {
        "cnv_kind" => "loss", "cnv_length" => len.to_i, "cnv_gene_symbols" => "MUC5B",
        "cnv_classification" => "uncertain_significance", "cnv_score" => 0.0
      } })
    end

    output = invoke(RUN: run.id)

    expect(output).to include("loss 236bp", "loss 118bp")
  end

  describe "when it has nothing to show" do
    it "does not tell you to run a stage that has already run" do
      annotated(100_000, { "cnv_kind" => "loss", "cnv_classification" => "benign",
                           "cnv_score" => -1.2 })

      output = invoke(RUN: run.id)

      expect(output).not_to include("annotate_local")
      expect(output).to include("no candidate", "benign×1")
    end

    # The genuinely-unannotated case still has to give that advice.
    it "says so when nothing in the run carries a classification at all" do
      annotated(100_000, { "cnv_kind" => "loss" })

      expect(invoke(RUN: run.id)).to include("annotate_local")
    end
  end
end
