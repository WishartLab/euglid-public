require "rails_helper"

RSpec.describe ReferenceSelection do
  let!(:top)    { Genome.create!(accession_number: "GCF_A.1", status: "complete") }
  let!(:second) { Genome.create!(accession_number: "GCF_B.1", status: "complete") }

  let(:job) do
    Job.create!(job_type: :file, status: :running,
                precheck_state: Job::PRECHECK_SCANNING,
                genome_file_path: "/data/uploads/job_x/genome.fasta")
  end

  let(:result) do
    {
      "success" => true,
      "awaiting_confirmation" => true,
      "candidates" => [
        { "rank" => 1, "accession" => "GCF_A.1", "score" => 0.91, "above_threshold" => true,
          "estimated_ani" => 0.9971,
          "genome_name" => "Saccharomyces cerevisiae", "common_name" => "baker's yeast",
          "sequence_length" => 12_071_326 },
        { "rank" => 2, "accession" => "GCF_B.1", "score" => 0.44, "above_threshold" => false,
          "estimated_ani" => nil }
      ],
      "scan_stats" => { "sequence_length" => 12_000_000, "adenine_count" => 3_000_000,
                        "cytosine_count" => 3_000_000, "thymine_count" => 3_000_000,
                        "guanine_count" => 3_000_000, "contig_count" => 17, "complete" => true }
    }
  end

  before { allow(ReferenceComparisonJob).to receive(:perform_async) }

  it "selects the top-ranked candidate and queues its comparison without asking" do
    expect(ReferenceComparisonJob).to receive(:perform_async).with(job.job_id).once

    described_class.new(job, result).select!

    job.reload
    expect(job.precheck_state).to eq(Job::PRECHECK_AUTO_SELECTED)
    expect(job.result_accession).to eq("GCF_A.1")
    expect(job.similarity_score).to eq(0.91)
    expect(job.status).to eq("running")
    expect(job.comparison_status).to eq("pending")
    expect(job.current_step).to eq("Selected the closest reference — preparing comparison")
    expect(job.awaiting_confirmation_at).to be_nil
  end

  it "stores the whole ranking, which the comparison preset and the pages read" do
    described_class.new(job, result).select!

    job.reload
    expect(job.match_candidates.map { |c| c["accession"] }).to eq(%w[GCF_A.1 GCF_B.1])
    expect(job.match_candidates.first["common_name"]).to eq("baker's yeast")
    # ReferenceComparisonJob#preset_for reads the selected candidate's estimate;
    # a withheld estimate stays an explicit nil.
    expect(job.match_candidates.first["estimated_ani"]).to eq(0.9971)
    expect(job.match_candidates.second).to include("estimated_ani" => nil)
    expect(job.scan_stats["contig_count"]).to eq(17)
  end

  it "keeps the protein tier's ranking and figures" do
    protein = result.deep_dup
    protein["candidates"].first.merge!("ranked_by" => "protein", "protein_containment" => 0.061,
                                       "protein_shared_hashes" => 1_220, "protein_reference_hashes" => 20_000,
                                       "likely_shared_rank" => "order", "likely_shared_taxon" => "Saccharomycetales")
    described_class.new(job, protein).select!

    expect(job.reload.match_candidates.first).to include(
      "ranked_by" => "protein", "protein_containment" => 0.061, "protein_shared_hashes" => 1_220,
      "protein_reference_hashes" => 20_000, "likely_shared_rank" => "order",
      "likely_shared_taxon" => "Saccharomycetales")
  end

  it "runs Helixer for a distant reference and not for a close one" do
    allow(BioServiceClient).to receive(:helixer_url).and_return("http://192.168.66.3:8000")
    allow(HelixerLineage).to receive(:for).and_return(HelixerLineage::Choice.new(model: "fungi", basis: "x", reason: nil))
    described_class.new(job, result).select!
    expect(job.reload.helixer_prediction.state).to eq("not_needed")

    job.helixer_prediction.destroy!
    job.update!(precheck_state: Job::PRECHECK_SCANNING)
    distant = result.merge("candidates" => [ result["candidates"].first.merge("estimated_ani" => nil, "ranked_by" => "protein") ])
    described_class.new(job.reload, distant).select!
    expect(job.reload.helixer_prediction.state).to eq("running")
  end

  it "selects a weak top match all the same: the threshold labels, it does not gate" do
    weak = result.deep_dup
    weak["candidates"].first["above_threshold"] = false

    described_class.new(job, weak).select!

    expect(job.reload.result_accession).to eq("GCF_A.1")
  end

  it "drops keys the bioservice sends that we don't model" do
    noisy = result.deep_dup
    noisy["candidates"].first["debug_blob"] = "x" * 10_000
    noisy["scan_stats"]["internal_timing"] = { "sketch_ms" => 12 }

    described_class.new(job, noisy).select!

    job.reload
    expect(job.match_candidates.first).not_to have_key("debug_blob")
    expect(job.scan_stats).not_to have_key("internal_timing")
  end

  it "skips a top candidate whose reference is no longer complete" do
    top.update!(status: "processing")

    described_class.new(job, result).select!

    expect(job.reload.result_accession).to eq("GCF_B.1")
    expect(job.similarity_score).to eq(0.44)
  end

  it "fails the job explicitly when no ranked reference is available" do
    Genome.where(accession_number: %w[GCF_A.1 GCF_B.1]).delete_all
    expect(ReferenceComparisonJob).not_to receive(:perform_async)

    described_class.new(job, result).select!

    job.reload
    expect(job.status).to eq("failed")
    expect(job.error_message).to match(/None of the matched references is available/)
    expect(job.completed_at).to be_present
  end

  it "fails the job explicitly on a ranking with no usable candidates" do
    described_class.new(job, result.merge("candidates" => [ { "rank" => 1 } ])).select!

    expect(job.reload.status).to eq("failed")
    expect(job.error_message).to eq("Reference matching returned no candidates.")
  end

  it "leaves a job cancelled during matching alone" do
    job.update!(status: :cancelled, precheck_state: Job::PRECHECK_DECLINED)
    expect(ReferenceComparisonJob).not_to receive(:perform_async)

    described_class.new(job, result).select!

    job.reload
    expect(job.status).to eq("cancelled")
    expect(job.result_accession).to be_nil
  end

  it "does not overwrite a cancellation with a failure" do
    job.update!(status: :cancelled, precheck_state: Job::PRECHECK_DECLINED)

    described_class.new(job, result.merge("candidates" => [])).select!

    expect(job.reload.status).to eq("cancelled")
  end

  it "starts one comparison when the same job is selected twice" do
    expect(ReferenceComparisonJob).to receive(:perform_async).once

    described_class.new(job, result).select!
    described_class.new(Job.find(job.id), result).select!
  end

  it "selects for a job parked on the retired confirmation gate" do
    job.update!(precheck_state: Job::PRECHECK_AWAITING, awaiting_confirmation_at: 1.hour.ago,
                match_candidates: result["candidates"], scan_stats: result["scan_stats"])

    described_class.new(job, "candidates" => job.match_candidates).select!

    job.reload
    expect(job.precheck_state).to eq(Job::PRECHECK_AUTO_SELECTED)
    expect(job.result_accession).to eq("GCF_A.1")
    # A parked job's scan statistics were recorded when it paused.
    expect(job.scan_stats["sequence_length"]).to eq(12_000_000)
  end

  describe ".from_match" do
    # Version skew: an older bioservice ignores `precheck` and answers with a
    # plain match.
    it "selects a plain reference match as a single candidate" do
      described_class.from_match(
        job, "success" => true, "accession" => "GCF_A.1", "similarity_score" => 0.77
      ).select!

      job.reload
      expect(job.precheck_state).to eq(Job::PRECHECK_AUTO_SELECTED)
      expect(job.result_accession).to eq("GCF_A.1")
      expect(job.match_candidates).to eq([
        { "rank" => 1, "accession" => "GCF_A.1", "score" => 0.77, "above_threshold" => true }
      ])
    end
  end
end
