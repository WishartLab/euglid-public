require "rails_helper"

# FileAnnotationJob is the branch point for reference selection: the same
# bioservice response shape can mean "here is the ranking" or "finished".
# Getting the order wrong would compare against a reference without storing the
# ranking it came from, so each branch is pinned down here.
RSpec.describe FileAnnotationJob do
  let(:job) do
    Job.create!(job_type: :file, status: :queued,
                genome_file_path: "/data/uploads/job_x/genome.fasta",
                genome_filename: "genome.fasta")
  end

  describe "where the request goes" do
    # Uploads are saved under Rails.root, a release directory whose data/uploads
    # links into the shared data directory. The pipeline host has only the shared
    # directory, so the path it is sent must be the real one.
    around do |example|
      saved = ENV["BIO_SERVICE_PIPELINE_URL"]
      Dir.mktmpdir do |dir|
        shared = File.join(dir, "shared", "uploads", "job_x")
        FileUtils.mkdir_p(shared)
        File.write(File.join(shared, "genome.fasta"), ">c1\nACGT\n")
        FileUtils.mkdir_p(File.join(dir, "release", "data"))
        File.symlink(File.join(dir, "shared", "uploads"), File.join(dir, "release", "data", "uploads"))
        @release_path = File.join(dir, "release", "data", "uploads", "job_x", "genome.fasta")
        @real_path = File.realpath(File.join(shared, "genome.fasta"))
        example.run
      ensure
        ENV["BIO_SERVICE_PIPELINE_URL"] = saved
      end
    end

    it "sends the upload's real path to the pipeline host" do
      ENV["BIO_SERVICE_PIPELINE_URL"] = "http://192.168.66.2:8000"
      job.update!(genome_file_path: @release_path)

      expect(BioServiceClient).to receive(:post)
        .with("/process/file-annotation", hash_including(genome_file_path: @real_path),
              url: "http://192.168.66.2:8000")
        .and_return("success" => true)

      described_class.new.perform(job.job_id)
    end

    # De novo prediction is gone from the bioservice. A historical ab initio
    # job, if it is ever run again, is matched like any other upload.
    it "never asks for de novo, even for a historical ab initio job" do
      job.update!(annotation_mode: :abinitio)

      expect(BioServiceClient).to receive(:post) do |_path, payload|
        expect(payload).not_to have_key(:annotation_mode)
        { "success" => true }
      end

      described_class.new.perform(job.job_id)
    end
  end

  describe "the precheck flag in the request payload" do
    before { allow(BioServiceClient).to receive(:post).and_return("success" => true) }

    it "is sent for a gated job" do
      job.update!(precheck_state: Job::PRECHECK_SCANNING)

      expect(BioServiceClient).to receive(:post)
        .with("/process/file-annotation", hash_including(precheck: true), url: BioServiceClient.pipeline_url)
        .and_return("success" => true)

      described_class.new.perform(job.job_id)
    end

    it "is omitted for an ungated job, so rake and API callers are unaffected" do
      expect(BioServiceClient).to receive(:post) do |_path, payload|
        expect(payload).not_to have_key(:precheck)
        { "success" => true }
      end

      described_class.new.perform(job.job_id)
    end
  end

  context "when the bioservice hands back the ranking" do
    let!(:reference) { Genome.create!(accession_number: "GCF_000146045.2", status: "complete") }
    let(:result) do
      {
        "success" => true,
        "awaiting_confirmation" => true,
        "accession" => "GCF_000146045.2",
        "similarity_score" => 0.87,
        "candidates" => [
          { "rank" => 1, "accession" => "GCF_000146045.2", "score" => 0.87, "above_threshold" => true }
        ],
        "scan_stats" => { "sequence_length" => 12_071_326, "adenine_count" => 3_766_349,
                          "cytosine_count" => 2_320_576, "thymine_count" => 3_753_080,
                          "guanine_count" => 2_231_321, "contig_count" => 17, "complete" => true }
      }
    end

    before do
      allow(BioServiceClient).to receive(:post).and_return(result)
      job.update!(precheck_state: Job::PRECHECK_SCANNING)
    end

    it "selects the top candidate and starts its comparison" do
      expect(JobResultFinalizer).not_to receive(:new)
      expect(ReferenceComparisonJob).to receive(:perform_async).with(job.job_id)

      described_class.new.perform(job.job_id)

      job.reload
      expect(job.precheck_state).to eq(Job::PRECHECK_AUTO_SELECTED)
      expect(job.status).to eq("running")
      expect(job.result_accession).to eq("GCF_000146045.2")
      expect(job.similarity_score).to eq(0.87)
      expect(job.comparison_status).to eq("pending")
      expect(job.match_candidates.first["accession"]).to eq("GCF_000146045.2")
      expect(job.scan_stats["sequence_length"]).to eq(12_071_326)
    end

    it "discards the answer for a job cancelled while it was matched" do
      allow(BioServiceClient).to receive(:post) do
        job.update!(status: :cancelled, precheck_state: Job::PRECHECK_DECLINED)
        result
      end
      expect(ReferenceComparisonJob).not_to receive(:perform_async)

      described_class.new.perform(job.job_id)

      job.reload
      expect(job.status).to eq("cancelled")
      expect(job.result_accession).to be_nil
    end

    # The upload is deleted on cancel, so the scan usually fails afterwards.
    it "does not turn a cancelled job into a failed one" do
      allow(BioServiceClient).to receive(:post) do
        job.update!(status: :cancelled, precheck_state: Job::PRECHECK_DECLINED)
        { "success" => false, "error" => "Genome file not found" }
      end

      described_class.new.perform(job.job_id)

      expect(job.reload.status).to eq("cancelled")
      expect(job.error_message).to be_nil
    end
  end

  context "when the bioservice returns a finished result" do
    it "keeps a reference match running until its comparison finishes" do
      allow(BioServiceClient).to receive(:post)
        .and_return("success" => true, "accession" => "GCF_000146045.2", "similarity_score" => 0.99)
      expect(ReferenceComparisonJob).to receive(:perform_async).with(job.job_id)

      described_class.new.perform(job.job_id)

      job.reload
      expect(job.status).to eq("running")
      expect(job.comparison_status).to eq("pending")
      expect(job.result_accession).to eq("GCF_000146045.2")
    end

    # On our side, often a deploy restarting the bioservice: retried like any
    # other unanticipated failure, the job left running on its step meanwhile.
    it "re-raises for a retry when the bioservice is unavailable" do
      allow(BioServiceClient).to receive(:post)
        .and_raise(BioServiceClient::Unavailable.new("Bio service unavailable: connection refused"))

      expect { described_class.new.perform(job.job_id) }.to raise_error(BioServiceClient::Unavailable)

      job.reload
      expect(job.status).to eq("running")
      expect(job.error_message).to be_nil
      expect(job.error_detail).to include("connection refused")
    end
  end

  # A submission that names an NCBI accession has no genome until it is
  # downloaded; matching starts only once it is in place.
  describe "a genome named by accession" do
    let(:named) do
      Job.create!(job_type: :file, status: :queued, genome_filename: "GCF_000146045.2",
                  genome_accession: "GCF_000146045.2")
    end

    it "downloads it first, then matches the downloaded genome" do
      # As GenomeAccessionFetch does: the worker's own job gets the genome path.
      allow(GenomeAccessionFetch).to receive(:new) do |job|
        instance_double(GenomeAccessionFetch).tap do |fetch|
          allow(fetch).to receive(:fetch!) { job.update!(genome_file_path: "/data/uploads/#{job.job_id}/genome.fasta") }
        end
      end
      allow(BioServiceClient).to receive(:post).and_return("success" => true)

      described_class.new.perform(named.job_id)

      expect(BioServiceClient).to have_received(:post)
        .with("/process/file-annotation", hash_including(genome_file_path: "/data/uploads/#{named.job_id}/genome.fasta"),
              url: anything)
    end

    it "stops when the download failed or the job was cancelled" do
      allow(GenomeAccessionFetch).to receive(:new).and_return(instance_double(GenomeAccessionFetch, fetch!: false))
      allow(BioServiceClient).to receive(:post)

      described_class.new.perform(named.job_id)

      expect(BioServiceClient).not_to have_received(:post)
    end

    it "does not download again on a retry once the genome is in place" do
      named.update!(genome_file_path: "/data/uploads/#{named.job_id}/genome.fasta")
      allow(GenomeAccessionFetch).to receive(:new)
      allow(BioServiceClient).to receive(:post).and_return("success" => true)

      described_class.new.perform(named.job_id)

      expect(GenomeAccessionFetch).not_to have_received(:new)
    end
  end
end
