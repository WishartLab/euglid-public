require "rails_helper"
require "tmpdir"

# The stage that writes AnnotSV's reading of each SV and stranger's of each
# repeat onto the alleles, and adds the repeats stranger flags to the candidates.
RSpec.describe StructuralRunAnnotator do
  around do |example|
    Dir.mktmpdir do |root|
      @root = root
      example.run
    end
  end

  let(:job) { Job.create!(job_type: :vcf_file, status: :running) }
  let(:run) do
    AnalysisRun.create!(job: job, assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
                        annotation_provider: AnalysisRun::PROVIDER_NATIVE, study_design: AnalysisRun::TRIO)
  end

  def plant(pos, ref:, alt:, end_pos:, surfaced: false)
    hash = Allele.canonical_hash(assembly_accession: run.assembly_accession, chromosome_accession: "NC_000004.12",
                                 pos: pos, ref: ref, alt: alt, end_pos: end_pos)
    allele = Allele.create!(assembly_accession: run.assembly_accession, chromosome_accession: "NC_000004.12",
                            chrom_label: "chr4", pos: pos, end_pos: end_pos, ref: ref, alt: alt, allele_hash: hash,
                            variant_class: { "<STR" => Allele::STR, "<INV" => Allele::INV }
                                             .find { |prefix, _| alt.start_with?(prefix) }&.last || Allele::CNV)
    RunVariant.create!(analysis_run: run, allele: allele, first_pass_ordinal: surfaced ? 1 : nil,
                       first_pass_template: surfaced ? FilterTemplates::DEFAULT : nil)
    allele
  end

  def payload_for(allele)
    AlleleAnnotation.find_by(allele_id: allele.id, analysis_run_id: run.id, source_key: AlleleAnnotation::NATIVE_SOURCE)&.payload
  end

  def stamp_of(allele) = RunVariant.find_by!(analysis_run: run, allele: allele).slice(:first_pass_ordinal, :first_pass_template)

  def answer(readings)
    work = File.join(@root, "uploads", job.job_id, "structural")
    FileUtils.mkdir_p(work)
    path = File.join(work, "structural.jsonl")
    File.write(path, readings.map(&:to_json).join("\n") + "\n")
    { "success" => true, "results_path" => path,
      "receipt" => { "annotsv" => { "tool" => "AnnotSV 3.5.9", "records" => 2 },
                     "stranger" => { "tool" => "stranger 0.10.2", "statuses" => { "full_mutation" => 1 } }, "seconds" => 31.2 } }
  end

  before do
    merged = File.join(@root, "uploads", job.job_id, "merge", "merged.vcf.gz")
    FileUtils.mkdir_p(File.dirname(merged))
    File.write(merged, "")
    File.write("#{merged}.tbi", "")
    job.update!(genome_file_path: merged)
    run.samples.create!(name: "kid", ordinal: 0, pedigree_role: Sample::PROBAND)
  end

  it "writes each tool's reading onto its allele and adds the repeats stranger flags to the candidates" do
    htt = plant(3_074_876, ref: "C", alt: "<STR45>", end_pos: 3_074_933)
    deletion = plant(5_000_000, ref: "N", alt: "<DEL>", end_pos: 5_400_000)
    benign = plant(6_000_000, ref: "N", alt: "<DEL>", end_pos: 6_001_000)
    claimed = plant(7_000_000, ref: "C", alt: "<STR50>", end_pos: 7_000_030, surfaced: true)
    inversion = plant(8_000_000, ref: "N", alt: "<INV>", end_pos: 8_200_000)
    wfs1 = { "gene" => "WFS1", "location" => "intron2-exon8", "cds_percent" => 88.1, "morbid" => true,
             "gencc" => %w[Definitive], "gencc_disease" => "Wolfram syndrome", "hi" => "1" }
    readings = [
      { "id" => "chr4|3074876|C|<STR45>|3074933",
        "str" => { "status" => "full_mutation", "normal_max" => 34, "pathologic_min" => 36, "disease" => "Huntington",
                   "inheritance" => "AD", "locus" => "HTT", "repeat_unit" => "CAG", "repeat_units" => "19/45",
                   "source" => "GeneReviews", "source_id" => "NBK1305" } },
      { "id" => "chr4|5000000|N|<DEL>|5400000",
        "annotsv" => { "sv_type" => "DEL", "class" => "likely_pathogenic", "acmg_class" => "4", "score" => 0.92,
                       "criteria" => [ "2A (cf P_loss_source, +1.00)" ], "gene_count" => 1, "gene_symbols" => %w[WFS1],
                       "genes" => [ wfs1 ] } },
      { "id" => "chr4|6000000|N|<DEL>|6001000",
        "annotsv" => { "sv_type" => "DEL", "class" => "benign", "acmg_class" => "1", "score" => -1.0,
                       "benign" => { "kind" => "loss", "sources" => %w[gnomAD], "af_max" => 0.31 } } },
      { "id" => "chr4|7000000|C|<STR50>|7000030", "str" => { "status" => "full_mutation", "locus" => "TEST" } },
      { "id" => "chr4|8000000|N|<INV>|8200000",
        "annotsv" => { "sv_type" => "INV", "breakend" => true, "gene_count" => 2, "genes_whole" => 3,
                       "gene_symbols" => %w[FGFR3 LETM1],
                       "genes" => [ { "gene" => "FGFR3", "location" => "intron9-intron9" } ] } },
      { "id" => "chr9|1|N|<DEL>|5", "annotsv" => { "sv_type" => "DEL", "class" => "benign" } }
    ]
    expect(BioServiceClient).to receive(:structural)
      .with(hash_including(vcf_path: job.genome_file_path, proband: "kid")).and_return(answer(readings))

    receipt = described_class.new(run).annotate!

    expect(payload_for(htt)).to include("str_status" => "full_mutation", "str_disease" => "Huntington",
                                        "str_repeat_units" => "19/45", "str_pathologic_min" => 36)
    expect(payload_for(deletion)).to include("annotsv_sv_type" => "DEL", "annotsv_class" => "likely_pathogenic",
                                             "annotsv_acmg_class" => "4", "annotsv_score" => 0.92,
                                             "annotsv_gene_count" => 1, "annotsv_genes" => [ wfs1 ])
    expect(payload_for(deletion)).to include("sv_gene_symbols" => "WFS1")
    expect(payload_for(benign)).to include("annotsv_benign" => { "kind" => "loss", "sources" => %w[gnomAD], "af_max" => 0.31 })
    expect(payload_for(inversion)).to include("annotsv_sv_type" => "INV", "annotsv_breakend" => true,
                                              "annotsv_genes_whole" => 3, "sv_gene_symbols" => "FGFR3;LETM1")
    expect(payload_for(deletion)).not_to have_key("annotsv_breakend")
    expect(payload_for(inversion)).not_to have_key("annotsv_class")
    expect(stamp_of(htt)).to eq("first_pass_ordinal" => 1, "first_pass_template" => "structural")
    # AnnotSV's class is a second opinion and surfaces nothing (EUGLID's scorer
    # decides the cascade for copy-number calls).
    expect(stamp_of(deletion)).to eq("first_pass_ordinal" => nil, "first_pass_template" => nil)
    expect(stamp_of(benign)).to eq("first_pass_ordinal" => nil, "first_pass_template" => nil)
    expect(stamp_of(inversion)).to eq("first_pass_ordinal" => nil, "first_pass_template" => nil)
    expect(stamp_of(claimed)).to eq("first_pass_ordinal" => 1, "first_pass_template" => FilterTemplates::DEFAULT)
    expect(receipt).to include("alleles_processed" => 6, "alleles_matched" => 5, "surfaced" => 1, "tool_seconds" => 31.2)
    expect(receipt["annotsv"]).to include("tool" => "AnnotSV 3.5.9")
    expect(run.reload.available_fields).to include("annotsv_class", "sv_gene_symbols", "str_status")
  end

  it "replaces its own earlier additions when it runs again" do
    earlier = plant(5_000_000, ref: "N", alt: "<DEL>", end_pos: 5_400_000)
    RunVariant.where(allele: earlier).update_all(first_pass_ordinal: 1, first_pass_template: "structural")
    allow(BioServiceClient).to receive(:structural).and_return(answer([]))

    described_class.new(run).annotate!

    expect(stamp_of(earlier)).to eq("first_pass_ordinal" => nil, "first_pass_template" => nil)
  end

  it "is a skip with a reason when there is no proband, no file or no bioservice" do
    run.samples.update_all(pedigree_role: nil)
    run.samples.create!(name: "other", ordinal: 1)
    expect { described_class.new(run).annotate! }.to raise_error(RunAnnotator::PreflightError, /no proband/)

    run.samples.where(name: "kid").update_all(pedigree_role: Sample::PROBAND)
    allow(BioServiceClient).to receive(:structural).and_raise(BioServiceClient::Unavailable.new("refused"))
    expect { described_class.new(run).annotate! }.to raise_error(RunAnnotator::PreflightError, /could not be reached/)

    FileUtils.rm_f(job.genome_file_path)
    expect { described_class.new(run).annotate! }.to raise_error(RunAnnotator::PreflightError, /no longer on disk/)
  end

  it "runs before the candidates' rows are filled, beside Exomiser" do
    expect(LocalRunAnnotation::BEFORE_BASE).to eq(%w[exomiser structural])
    expect(LocalRunAnnotation::STAGES.keys.first(3)).to eq(%w[exomiser structural homozygosity])
  end
end
