require "rails_helper"
require "tmpdir"

# X7 over HTTP: the first request queues the build and answers 202, the export
# menu polls with status=1, and once the file is built the same URL sends it.
RSpec.describe "Annotated VCF export", type: :request do
  include Devise::Test::IntegrationHelpers

  let(:user) { User.create!(email: "owner@example.test", password: "correct-horse-battery-staple") }
  let(:job) { Job.create!(job_type: :vcf_file, status: :completed, user_id: user.id) }
  let(:run) do
    AnalysisRun.create!(job: job, assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
                        annotation_provider: AnalysisRun::PROVIDER_NATIVE, study_design: AnalysisRun::SINGLETON)
  end

  around do |example|
    Dir.mktmpdir do |root|
      dir = File.join(root, "uploads", job.job_id, "norm")
      FileUtils.mkdir_p(dir)
      plain = File.join(dir, "normalized.vcf")
      File.write(plain, "##fileformat=VCFv4.2\n##contig=<ID=chr2,length=242193529>\n" \
                        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n" \
                        "chr2\t1000\t.\tC\tT\t50\tPASS\t.\n")
      system(HtslibTools.bgzip, "-f", plain, exception: true)
      system(HtslibTools.tabix, "-f", "-p", "vcf", "#{plain}.gz", exception: true)
      job.update!(genome_file_path: "#{plain}.gz")
      example.run
    end
  end

  before do
    hash = Allele.canonical_hash(assembly_accession: run.assembly_accession,
                                 chromosome_accession: "NC_000002.12", pos: 1000, ref: "C", alt: "T")
    allele = Allele.create!(assembly_accession: run.assembly_accession, chromosome_accession: "NC_000002.12",
                            chrom_label: "chr2", pos: 1000, end_pos: 1000, ref: "C", alt: "T",
                            allele_hash: hash, variant_class: Allele::SNV)
    RunVariant.create!(analysis_run: run, allele: allele, first_pass_ordinal: 1)
    AlleleAnnotation.create!(allele: allele, analysis_run: run, source_key: AlleleAnnotation::NATIVE_SOURCE,
                             match_method: AlleleAnnotation::MATCH_INGEST,
                             payload: { "acmg_classification" => "uncertain_significance", "acmg_criteria" => %w[PM2] })
    sign_in user
  end

  def get_vcf(**params)
    get "/api/analysis_runs/#{run.id}/export", params: { format: "vcf", scope: "candidates", **params }
  end

  it "queues the build once, then sends the file and its index" do
    expect(AnnotatedVcfExportJob).to receive(:perform_async).once.with(run.id, "candidates")

    get_vcf(status: 1)
    expect(response).to have_http_status(:accepted)
    expect(JSON.parse(response.body)).to include("status" => "preparing")

    get_vcf(status: 1)
    expect(response).to have_http_status(:accepted)

    AnnotatedVcfExportJob.new.perform(run.id, "candidates")

    get_vcf(status: 1)
    expect(JSON.parse(response.body)).to include("status" => "ready", "filename" => "euglid_run#{run.id}_candidates.annotated.vcf.gz")

    get_vcf
    expect(response).to have_http_status(:ok)
    expect(response.headers["Content-Disposition"]).to include(".annotated.vcf.gz")
    expect(response.body.byteslice(0, 2).bytes).to eq([ 0x1f, 0x8b ])

    get_vcf(index: 1)
    expect(response.headers["Content-Disposition"]).to include(".vcf.gz.tbi")
  end

  it "says why a run without a VCF cannot be exported this way" do
    run.update!(annotation_provider: AnalysisRun::PROVIDER_EXTERNAL)

    get_vcf(status: 1)
    expect(response).to have_http_status(:unprocessable_content)
    expect(JSON.parse(response.body)).to include("status" => "unavailable")
    expect(JSON.parse(response.body)["error"]).to include("annotated table")
  end
end
