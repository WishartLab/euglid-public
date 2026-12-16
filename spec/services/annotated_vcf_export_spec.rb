require "rails_helper"
require "tmpdir"

# X7: a human run leaves as an annotated, indexed VCF, the shape every other tool
# reads, with the suggestion and the reviewer's call in separate fields and the
# receipt in the header. Built with the real htslib tools against a small trio
# file shaped like the merged one the pipeline keeps.
RSpec.describe AnnotatedVcfExport do
  around do |example|
    Dir.mktmpdir do |root|
      @root = root
      example.run
    end
  end

  let(:job) { Job.create!(job_type: :vcf_file, status: :completed) }
  let(:run) do
    AnalysisRun.create!(job: job, assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
                        annotation_provider: AnalysisRun::PROVIDER_NATIVE,
                        study_design: AnalysisRun::TRIO, pipeline_version: "test_v1",
                        tool_versions: { "_acmg" => { "status" => "complete" } })
  end

  # A merged-trio record carrying two ALTs, as `bcftools merge` writes them, and
  # a plain record. The ingester split the first, so the run holds three alleles.
  def write_vcf!
    dir = File.join(@root, "uploads", job.job_id, "merge")
    FileUtils.mkdir_p(dir)
    plain = File.join(dir, "merged.vcf")
    File.write(plain, <<~VCF)
      ##fileformat=VCFv4.2
      ##contig=<ID=chr2,length=242193529>
      ##contig=<ID=chr7,length=159345973>
      ##INFO=<ID=DP,Number=1,Type=Integer,Description="Depth">
      ##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
      #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tHG005\tHG007\tHG006
      chr2\t1000\t.\tC\tT,G\t50\tPASS\tDP=30\tGT\t0/1\t0/2\t0/0
      chr7\t2918597\t.\tG\tA\t50\tPASS\tDP=40\tGT\t0|1\t0/1\t./.
    VCF
    system(HtslibTools.bgzip, "-f", plain, exception: true)
    system(HtslibTools.tabix, "-f", "-p", "vcf", "#{plain}.gz", exception: true)
    job.update!(genome_file_path: "#{plain}.gz")
  end

  def plant(chrom:, accession:, pos:, ref:, alt:, payload:, surfaced: true, inheritance: nil)
    hash = Allele.canonical_hash(assembly_accession: run.assembly_accession,
                                 chromosome_accession: accession, pos: pos, ref: ref, alt: alt)
    allele = Allele.create!(assembly_accession: run.assembly_accession, chromosome_accession: accession,
                            chrom_label: chrom, pos: pos, end_pos: pos, ref: ref, alt: alt,
                            allele_hash: hash, variant_class: Allele::SNV)
    RunVariant.create!(analysis_run: run, allele: allele, inheritance: inheritance,
                       first_pass_ordinal: surfaced ? 1 : nil,
                       first_pass_template: surfaced ? "rare_disease" : nil)
    AlleleAnnotation.create!(allele: allele, analysis_run: run, source_key: AlleleAnnotation::NATIVE_SOURCE,
                             match_method: AlleleAnnotation::MATCH_INGEST, payload: payload)
    allele
  end

  let!(:card11) do
    plant(chrom: "chr7", accession: "NC_000007.14", pos: 2_918_597, ref: "G", alt: "A", inheritance: "inherited",
          payload: {
            "gene_symbol" => "CARD11", "typeseq" => "splicing", "vep_hgvsc" => "ENST00000396946.9:c.2511-10C>T",
            "vep_mane_select" => "NM_032415.7", "clinvar_clnsig" => "Likely_benign", "clinvar_review_stars" => 1,
            "clinvar_variation_id" => "2923032", "gnomad_exome_all" => 1.21692e-05,
            "gnomad_exome_af_grpmax" => 0.000139868, "gnomad_genome_af_grpmax" => 0.000386399,
            "gnomad_exome_nhomalt" => 0, "gnomad_genome_nhomalt" => 0,
            "acmg_classification" => "uncertain_significance", "acmg_criteria" => %w[PM2 BP6],
            "acmg_evidence" => { "PM2" => { "strength" => "supporting" }, "BP6" => { "strength" => "supporting" } },
            "acmg_clinvar_comparison" => { "clinvar" => "Likely benign", "agrees" => false }
          })
  end
  let!(:candidate) do
    plant(chrom: "chr2", accession: "NC_000002.12", pos: 1_000, ref: "C", alt: "T",
          payload: { "gene_symbol" => "SCN2A", "effect" => "nonsynonymous SNV", "revel_score" => 0.91,
                     "acmg_classification" => "likely_pathogenic", "acmg_criteria" => %w[PVS1 PM2],
                     "acmg_evidence" => { "PVS1" => { "strength" => "moderate", "why" => "a; b = c" },
                                          "PM2" => { "strength" => "supporting" } } })
  end
  let!(:passenger) do
    plant(chrom: "chr2", accession: "NC_000002.12", pos: 1_000, ref: "C", alt: "G", surfaced: false,
          payload: { "gene_symbol" => "SCN2A" })
  end

  def query(path, format)
    out, status = Open3.capture2(HtslibTools.bcftools, "query", "-f", format, path)
    raise "bcftools query failed" unless status.success?

    out.lines.map(&:chomp)
  end

  def header(path)
    Open3.capture2(HtslibTools.bcftools, "view", "-h", path).first
  end

  before { write_vcf! }

  it "writes the candidates as split, indexed records with EUGLID's fields" do
    export = described_class.new(run, scope: "candidates")
    export.build!

    expect(File).to exist(export.index_path)
    expect(query(export.path, "%CHROM:%POS:%REF:%ALT\t%INFO/EUGLID_CLASS\t%INFO/EUGLID_CRITERIA\t%INFO/DP\t[%GT,]\n"))
      .to eq([
        "chr2:1000:C:T\tlikely_pathogenic\tPVS1_Moderate,PM2_Supporting\t30\t0/1,0/0,0/0,",
        "chr7:2918597:G:A\tuncertain_significance\tPM2_Supporting,BP6\t40\t0|1,0/1,./.,"
      ])
  end

  it "keeps the suggestion and ClinVar's disagreement in their own fields" do
    export = described_class.new(run, scope: "candidates")
    export.build!

    row = query(export.path, "%POS\t%INFO/EUGLID_CLINVAR_SIG\t%INFO/EUGLID_CLINVAR_STARS\t%INFO/EUGLID_CLINVAR_AGREES\t" \
                             "%INFO/EUGLID_HGVSC\t%INFO/EUGLID_GNOMAD_GRPMAX_AF\t%INFO/EUGLID_PASS\t%INFO/EUGLID_REVIEWED_CLASS\n")
          .find { |line| line.start_with?("2918597") }
    expect(row.split("\t")).to eq(
      [ "2918597", "Likely_benign", "1", "no", "ENST00000396946.9:c.2511-10C>T", "0.000386399",
        "rare_disease:1", "." ]
    )
  end

  it "exports every variant of the run with scope all, and none it does not hold" do
    export = described_class.new(run, scope: "all")
    export.build!

    expect(query(export.path, "%POS:%ALT\n")).to eq([ "1000:T", "1000:G", "2918597:A" ])
  end

  it "carries the receipt and the research-use notice in the header" do
    export = described_class.new(run, scope: "candidates")
    export.build!
    text = header(export.path)

    expect(text).to include("##EUGLIDResearchUse=#{VariantResearchUse::HUMAN}")
    expect(text).to include("##INFO=<ID=EUGLID_REVIEWED_CLASS")
    receipt = JSON.parse(text[/^##EUGLID_receipt=(.+)$/, 1])
    expect(receipt).to include("analysis_run" => run.id, "scope" => "candidates", "rows" => 2)
    expect(receipt["catalogs"]).to be_a(Hash)
  end

  it "is rebuilt once a reviewer records a class, and carries it beside the suggestion" do
    export = described_class.new(run, scope: "candidates")
    export.build!
    expect(export).to be_ready

    reviewer = User.create!(email: "r@example.test", password: "correct-horse-battery-staple", reviewer: true)
    VariantAssessment.create!(allele_id: candidate.id, analysis_run: run, classification: VariantAssessment::PATHOGENIC,
                              criteria: %w[PVS1 PS2], author_user_id: reviewer.id, rationale: "segregates",
                              asserted_at: Time.current)
    expect(export).not_to be_ready

    export.build!
    row = query(export.path, "%POS\t%INFO/EUGLID_CLASS\t%INFO/EUGLID_REVIEWED_CLASS\t%INFO/EUGLID_REVIEWED_CRITERIA\n").first
    expect(row).to eq("1000\tlikely_pathogenic\tpathogenic\tPVS1,PS2")
  end

  it "refuses a run that has no VCF to annotate, and says why" do
    run.update!(annotation_provider: AnalysisRun::PROVIDER_EXTERNAL)
    expect { described_class.new(run).build! }.to raise_error(described_class::Unavailable, /annotated table/)

    run.update!(annotation_provider: AnalysisRun::PROVIDER_NATIVE)
    job.update!(genome_file_path: File.join(@root, "missing.vcf.gz"))
    expect { described_class.new(run).build! }.to raise_error(described_class::Unavailable, /no longer on disk/)
  end

  it "keeps the export inside the job's own upload directory" do
    export = described_class.new(run, scope: "candidates")

    expect(export.path).to start_with(File.join(@root, "uploads", job.job_id, "exports"))
    expect(JobArtifacts.upload_dir(job)).to eq(File.join(@root, "uploads", job.job_id))
  end
end
