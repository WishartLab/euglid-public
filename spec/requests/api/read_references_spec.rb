require "rails_helper"

# Reference bases for the read view, in the reads' own build: GRCh38 from the
# human genome's chromosomes, GRCh37 from liftover's two FASTAs, chosen by how
# the reads name the contig. samtools' read is stubbed; what is tested is which
# file and name are read, the limits, and the guard.
RSpec.describe "Api::ReadReferences", type: :request do
  let(:job) { Job.create!(job_type: :vcf_file, status: :completed, claim_digest: claim_as!) }
  let(:run) do
    AnalysisRun.create!(job: job, assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
                        annotation_provider: AnalysisRun::PROVIDER_NATIVE, study_design: AnalysisRun::TRIO)
  end
  let(:root) { Dir.mktmpdir }

  before do
    FileUtils.mkdir_p(File.join(root, "liftover", "GRCh37"))
    FileUtils.mkdir_p(File.join(root, "liftover", "hg19"))
    File.write(File.join(root, "liftover", "GRCh37", "human_g1k_v37.fasta.fai"), "20\t63025520\t0\t60\t61\nMT\t16569\t0\t60\t61\n")
    File.write(File.join(root, "liftover", "hg19", "hg19.fa.fai"), "chr20\t63025520\t0\t50\t51\nchrM\t16571\t0\t50\t51\n")
    %w[human_g1k_v37.fasta].each { |f| FileUtils.touch(File.join(root, "liftover", "GRCh37", f)) }
    FileUtils.touch(File.join(root, "liftover", "hg19", "hg19.fa"))
    ReadReference.instance_variable_set(:@fai, nil)
  end

  around do |example|
    saved = ENV.to_h.slice("VARIANT_CATALOG_ROOT", "GRCH37_FASTA_PATH", "HG19_FASTA_PATH")
    ENV["VARIANT_CATALOG_ROOT"] = root
    ENV.delete("GRCH37_FASTA_PATH")
    ENV.delete("HG19_FASTA_PATH")
    example.run
  ensure
    %w[VARIANT_CATALOG_ROOT GRCH37_FASTA_PATH HG19_FASTA_PATH].each { |k| saved.key?(k) ? ENV[k] = saved[k] : ENV.delete(k) }
    FileUtils.remove_entry(root)
    ReadReference.instance_variable_set(:@fai, nil)
  end

  def get_reference(**params)
    get "/api/analysis_runs/#{run.id}/reads/reference", params: params
    response.parsed_body
  end

  it "reads GRCh38 from the human genome's chromosome, by any name for it" do
    chromosome = Chromosome.create!(chr_accession: "NC_000020.11", sequence_length: 64_444_167)
    expect(ReferenceSequence).to receive(:window).with(chromosome, 99, 103).and_return("acgtN")

    body = get_reference(build: "GRCh38", contig: "20", start: 100, stop: 104)

    expect(response).to have_http_status(:ok)
    expect(body).to include("contig" => "20", "length" => 64_444_167, "start" => 100, "stop" => 104, "bases" => "ACGTN")
    expect(response.headers["Cache-Control"]).to include("no-store")
  end

  it "reads GRCh37 from 1000 Genomes' FASTA for 20 and MT, and from hg19's for chr20 and chrM" do
    b37 = File.join(root, "liftover", "GRCh37", "human_g1k_v37.fasta")
    hg19 = File.join(root, "liftover", "hg19", "hg19.fa")
    expect(ReferenceSequence).to receive(:file_window).with(b37, "MT", 0, 9).and_return("gatcacaggt")
    expect(ReferenceSequence).to receive(:file_window).with(hg19, "chrM", 0, 9).and_return("GATCACAGGT")

    expect(get_reference(build: "GRCh37", contig: "M", start: 1, stop: 10)).to include("length" => 16_569, "bases" => "GATCACAGGT")
    expect(get_reference(build: "GRCh37", contig: "chrM", start: 1, stop: 10)).to include("length" => 16_571)
    expect(get_reference(build: "GRCh37", contig: "chr20")).to eq("build" => "GRCh37", "contig" => "chr20", "length" => 63_025_520)
  end

  it "cuts a window at the contig's end and refuses one too wide or out of order" do
    expect(ReferenceSequence).to receive(:file_window).with(anything, "MT", 16_559, 16_568).and_return("A" * 10)

    expect(get_reference(build: "GRCh37", contig: "MT", start: 16_560, stop: 17_000)).to include("stop" => 16_569)
    get_reference(build: "GRCh37", contig: "20", start: 1, stop: ReadReference::MAX_SPAN + 1)
    expect(response).to have_http_status(:bad_request)
    get_reference(build: "GRCh37", contig: "20", start: 10, stop: 5)
    expect(response).to have_http_status(:bad_request)
  end

  it "says which contig or build it does not have" do
    expect(get_reference(build: "GRCh37", contig: "GL000220.1")["error"]).to include("GRCh37 has no contig GL000220.1")
    expect(response).to have_http_status(:not_found)
    expect(get_reference(build: "GRCh38", contig: "chrUn_KI270302v1")["error"]).to include("GRCh38 has no contig")
    get_reference(build: "hg18", contig: "chr20")
    expect(response).to have_http_status(:bad_request)
  end

  it "answers a stranger's run as missing" do
    run.job.update!(claim_digest: foreign_claim_digest)

    get_reference(build: "GRCh37", contig: "20")
    expect(response).to have_http_status(:not_found)
    expect(response.parsed_body["error"]).to eq("Analysis run not found")
  end
end
