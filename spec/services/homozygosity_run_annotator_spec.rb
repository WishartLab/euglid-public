require "rails_helper"
require "tmpdir"

# The run-level stage that asks the bioservice for runs of homozygosity and UPD
# once the samples have their roles, and keeps the answer as its receipt.
RSpec.describe HomozygosityRunAnnotator do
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
  let(:answer) do
    { "success" => true, "seconds" => 412.0,
      "roh" => { "regions" => [ { "chrom" => "chr15", "start" => 20_000_000, "end" => 92_000_000, "length" => 72_000_000 } ],
                 "summary" => { "regions" => 1, "autosomal_mb" => 72.0, "f_roh" => 0.025 } },
      "upd" => { "regions" => [ { "chrom" => "chr15", "start" => 17_010_141, "end" => 101_916_528, "origin" => "maternal",
                                  "type" => "isodisomy/deletion", "informative_sites" => 26_613 } ] } }
  end

  before do
    merged = File.join(@root, "uploads", job.job_id, "merge", "merged.vcf.gz")
    FileUtils.mkdir_p(File.dirname(merged))
    File.write(merged, "")
    File.write("#{merged}.tbi", "")
    job.update!(genome_file_path: merged)
  end

  def trio!
    run.samples.create!(name: "NA12878", ordinal: 0, pedigree_role: Sample::PROBAND)
    run.samples.create!(name: "NA12891", ordinal: 1, pedigree_role: Sample::FATHER)
    run.samples.create!(name: "NA12892", ordinal: 2, pedigree_role: Sample::MOTHER)
  end

  it "names the proband and both parents, and keeps the regions as its receipt" do
    trio!
    expect(BioServiceClient).to receive(:homozygosity) do |**request|
      expect(request).to include(vcf_path: job.genome_file_path, proband: "NA12878", mother: "NA12892", father: "NA12891")
      expect(request[:work_dir]).to end_with("uploads/#{job.job_id}/homozygosity")
      answer
    end

    receipt = described_class.new(run).annotate!

    expect(receipt).to include("status" => "complete", "proband" => "NA12878", "tool_seconds" => 412.0)
    expect(receipt["upd"]["regions"].sole).to include("origin" => "maternal", "informative_sites" => 26_613)
    expect(receipt["roh"]["summary"]).to include("autosomal_mb" => 72.0)
  end

  it "asks for runs alone for a single sample" do
    run.samples.create!(name: "solo", ordinal: 0)
    expect(BioServiceClient).to receive(:homozygosity).with(hash_including(proband: "solo", mother: nil, father: nil))
                                                    .and_return(answer.merge("upd" => { "skipped" => "UPD needs both parents in the run" }))

    expect(described_class.new(run).annotate!["upd"]).to eq("skipped" => "UPD needs both parents in the run")
  end

  it "is a skip with a reason when there is no proband, no file, no answer or no bioservice" do
    run.samples.create!(name: "a", ordinal: 0)
    run.samples.create!(name: "b", ordinal: 1)
    expect { described_class.new(run).annotate! }.to raise_error(RunAnnotator::PreflightError, /no proband among its 2 samples/)

    run.samples.destroy_all
    trio!
    allow(BioServiceClient).to receive(:homozygosity).and_return("success" => false, "error" => "merged.vcf.gz has no index")
    expect { described_class.new(run).annotate! }.to raise_error(RunAnnotator::PreflightError, /no index/)

    allow(BioServiceClient).to receive(:homozygosity).and_raise(BioServiceClient::Unavailable.new("refused"))
    expect { described_class.new(run).annotate! }.to raise_error(RunAnnotator::PreflightError, /could not be reached/)

    FileUtils.rm_f(job.genome_file_path)
    expect { described_class.new(run).annotate! }.to raise_error(RunAnnotator::PreflightError, /no longer on disk/)
  end
end
