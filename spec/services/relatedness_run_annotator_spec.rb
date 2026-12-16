require "rails_helper"
require "tmpdir"

# The run-level stage that asks the bioservice for somalier's relatedness and
# keeps FamilyCheck's verdict as its receipt.
RSpec.describe RelatednessRunAnnotator do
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
    { "success" => true, "seconds" => 3.1, "version" => "0.3.7", "sites" => "sites.hg38.vcf.gz",
      "pairs" => [
        { "sample_a" => "NA12878", "sample_b" => "NA12891", "relatedness" => 0.505, "ibs0" => 0, "n" => 12_938 },
        { "sample_a" => "NA12878", "sample_b" => "NA12892", "relatedness" => 0.502, "ibs0" => 2, "n" => 13_104 },
        { "sample_a" => "NA12891", "sample_b" => "NA12892", "relatedness" => 0.012, "ibs0" => 1_332, "n" => 12_952 }
      ] }
  end

  before do
    merged = File.join(@root, "uploads", job.job_id, "merge", "merged.vcf.gz")
    FileUtils.mkdir_p(File.dirname(merged))
    File.write(merged, "")
    File.write("#{merged}.tbi", "")
    job.update!(genome_file_path: merged)
  end

  def trio!
    run.samples.create!(name: "NA12878", ordinal: 0, pedigree_role: Sample::PROBAND, sex: "female")
    run.samples.create!(name: "NA12891", ordinal: 1, pedigree_role: Sample::FATHER, sex: "male")
    run.samples.create!(name: "NA12892", ordinal: 2, pedigree_role: Sample::MOTHER)
  end

  it "sends every sample with its role and sex, and keeps the verdict as its receipt" do
    trio!
    expect(BioServiceClient).to receive(:relatedness) do |**request|
      expect(request[:samples]).to eq([ { name: "NA12878", role: "proband", sex: "female" },
                                        { name: "NA12891", role: "father", sex: "male" },
                                        { name: "NA12892", role: "mother", sex: nil } ])
      expect(request[:work_dir]).to end_with("uploads/#{job.job_id}/relatedness")
      answer
    end

    receipt = described_class.new(run).annotate!

    expect(receipt).to include("status" => "complete", "tool" => "somalier 0.3.7", "tool_seconds" => 3.1)
    expect(receipt["family"]["status"]).to eq("consistent")
  end

  it "is a skip with a reason for one sample, a host without somalier, or no bioservice" do
    run.samples.create!(name: "solo", ordinal: 0, pedigree_role: Sample::PROBAND)
    expect { described_class.new(run).annotate! }.to raise_error(RunAnnotator::PreflightError, /no declared family/)

    run.samples.destroy_all
    trio!
    allow(BioServiceClient).to receive(:relatedness).and_return("success" => true, "skipped" => "somalier is not installed on this host")
    expect { described_class.new(run).annotate! }.to raise_error(RunAnnotator::PreflightError, /not installed/)

    allow(BioServiceClient).to receive(:relatedness).and_raise(BioServiceClient::Unavailable.new("refused"))
    expect { described_class.new(run).annotate! }.to raise_error(RunAnnotator::PreflightError, /could not be reached/)
  end

  it "runs before both suggesters" do
    stages = LocalRunAnnotation::STAGES.keys
    expect(stages.index("relatedness")).to be < stages.index("cnv_score")
    expect(stages.index("relatedness")).to be < stages.index("acmg")
  end
end
