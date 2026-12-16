require "rails_helper"

RSpec.describe HelixerPrediction do
  around do |example|
    saved = ENV["HELIXER_SERVICE_URL"]
    ENV["HELIXER_SERVICE_URL"] = "http://192.168.66.3:8000"
    Dir.mktmpdir do |tmp|
      @tmp = tmp
      example.run
    ensure
      ENV["HELIXER_SERVICE_URL"] = saved
    end
  end

  let!(:genome) do
    create(:genome, accession_number: "GCF_000146045.2", kingdom: "Fungi", phylum: "Ascomycota",
                    taxonomic_lineage: "cellular organisms, Eukaryota, Opisthokonta, Fungi, Ascomycota")
  end
  let(:job) do
    record = Job.create!(job_type: :file, status: :running, result_accession: "GCF_000146045.2",
                         comparison_status: "pending")
    dir = File.join(@tmp, "uploads", record.job_id)
    FileUtils.mkdir_p(dir)
    File.write(File.join(dir, "genome.fasta"), ">c1\nACGT\n")
    record.update!(genome_file_path: File.join(dir, "genome.fasta"))
    record
  end

  describe ".start!" do
    it "records the lineage model and queues the prediction once" do
      expect(HelixerPredictionJob).to receive(:perform_async).with(job.job_id).once
      prediction = described_class.start!(job)
      expect(prediction).to have_attributes(state: "running", lineage: "fungi", step: "Waiting to start")
      expect(prediction.lineage_basis).to include("Fungi")
      # A repeated selection changes nothing and queues nothing more.
      expect(described_class.start!(job)).to eq(prediction)
      expect(described_class.count).to eq(1)
    end

    describe "by the selected reference's estimated identity" do
      def matched(ani, others: [])
        job.update!(match_candidates: others + [ { "rank" => 1, "accession" => "GCF_000146045.2", "estimated_ani" => ani } ])
      end

      it "does not run at 90% or more, and says why" do
        expect(HelixerPredictionJob).not_to receive(:perform_async)
        matched(0.973)
        prediction = described_class.start!(job)
        expect(prediction).to have_attributes(state: "not_needed", lineage: nil, step: nil)
        expect(prediction.reason).to start_with("Your genome is about 97.3% identical to its reference (estimated), " \
                                                "and EUGLID runs Helixer only below 90%")
        expect(prediction.finished_at).to be_present
        # It holds nothing: the comparison alone decides when the upload goes.
        expect(described_class.active).to be_empty
        expect(described_class.comparison_released!(job.reload)).to be(true)
      end

      it "runs just below 90% but not at it" do
        allow(HelixerPredictionJob).to receive(:perform_async)
        matched(0.90)
        expect(described_class.start!(job).state).to eq("not_needed")
        job.helixer_prediction.destroy!
        matched(0.8999)
        expect(described_class.start!(job.reload).state).to eq("running")
      end

      it "runs when the reference is too distant for an estimate, whatever another candidate's is" do
        expect(HelixerPredictionJob).to receive(:perform_async).with(job.job_id)
        matched(nil, others: [ { "rank" => 2, "accession" => "GCF_OTHER.1", "estimated_ani" => 0.99 } ])
        expect(described_class.start!(job).state).to eq("running")
      end

      it "gives the close reference as the reason even where Helixer could not run" do
        ENV["HELIXER_SERVICE_URL"] = nil
        matched(0.95)
        expect(described_class.start!(job).state).to eq("not_needed")
      end

      it "uses the point at which matching turns to proteins" do
        config = Rails.root.join("bioservice/config.py").read
        expect(config[/protein_tier_below_ani: float = ([\d.]+)/, 1].to_f).to eq(described_class::RUN_BELOW_ANI)
      end
    end

    it "records a reference without a Helixer model as unavailable, with the reason, and queues nothing" do
      genome.update!(taxonomic_lineage: "cellular organisms, Eukaryota, Sar, Alveolata, Apicomplexa", kingdom: nil)
      expect(HelixerPredictionJob).not_to receive(:perform_async)
      prediction = described_class.start!(job)
      expect(prediction).to have_attributes(state: "unavailable", lineage: nil)
      expect(prediction.reason).to include("Apicomplexa")
      expect(prediction.finished_at).to be_present
    end

    describe "when the submitter asked that the genome not be sent to Hugging Face" do
      before { job.update!(helixer_opt_out: true) }

      it "does not run, says why, and holds nothing" do
        expect(HelixerPredictionJob).not_to receive(:perform_async)
        prediction = described_class.start!(job)
        expect(prediction).to have_attributes(
          state: "declined", step: nil,
          reason: "The submitter asked that this genome not be sent to Hugging Face, where Helixer runs"
        )
        expect(prediction.finished_at).to be_present
        expect(described_class.active).to be_empty
        expect(described_class.comparison_released!(job.reload)).to be(true)
      end

      it "gives the reason Helixer would not have run anyway, where there is one" do
        expect(HelixerPredictionJob).not_to receive(:perform_async)
        job.update!(match_candidates: [ { "accession" => "GCF_000146045.2", "estimated_ani" => 0.97 } ])
        expect(described_class.start!(job).state).to eq("not_needed")
        job.helixer_prediction.destroy!
        job.update!(match_candidates: [])
        genome.update!(taxonomic_lineage: "cellular organisms, Eukaryota, Sar, Alveolata, Apicomplexa", kingdom: nil)
        expect(described_class.start!(job.reload).state).to eq("unavailable")
      end
    end

    it "records Helixer as unavailable when no Helixer service is configured" do
      ENV["HELIXER_SERVICE_URL"] = nil
      expect(HelixerPredictionJob).not_to receive(:perform_async)
      prediction = described_class.start!(job)
      expect(prediction).to have_attributes(state: "unavailable", lineage: "fungi",
                                            reason: "Helixer is not set up on this server yet",
                                            error_detail: "HELIXER_SERVICE_URL is not set")
    end

    it "never raises into the comparison's path, and says it could not start" do
      allow(HelixerLineage).to receive(:for).and_raise(RuntimeError, "taxonomy exploded")
      expect { described_class.start!(job) }.not_to raise_error
      expect(job.reload.helixer_prediction).to have_attributes(state: "failed", reason: "Helixer could not be started")
      expect(job.helixer_prediction.error_detail).to include("taxonomy exploded")
    end
  end

  describe "the upload's two readers" do
    let!(:prediction) { described_class.create!(job: job, state: "running", lineage: "fungi") }

    it "keeps the upload while Helixer runs, and frees it when Helixer ends after the comparison" do
      expect(described_class.comparison_released!(job)).to be(false)
      expect(prediction.reload.comparison_released_at).to be_present
      expect(prediction.finish!("completed")).to be(true)
      expect(prediction.finish!("failed")).to be_nil # ended once
      expect(prediction.reload.state).to eq("completed")
    end

    it "frees the upload to the comparison when Helixer has already ended" do
      expect(prediction.finish!("failed", reason: "x")).to be(false)
      expect(described_class.comparison_released!(job)).to be(true)
    end

    it "frees it at once for a job without a prediction" do
      prediction.destroy!
      expect(described_class.comparison_released!(job.reload)).to be(true)
    end
  end

  describe ".worker_died!" do
    let!(:prediction) { described_class.create!(job: job, state: "running", lineage: "fungi") }

    it "ends the prediction of a worker out of retries, and leaves the job alone" do
      described_class.worker_died!({ "class" => "HelixerPollJob", "args" => [ job.job_id, 1 ] }, RuntimeError.new("boom"))
      expect(prediction.reload).to have_attributes(state: "failed", reason: "Helixer's progress could not be followed")
      expect(prediction.error_detail).to include("boom")
      expect(job.reload.status).to eq("running")
    end

    it "ignores other workers" do
      described_class.worker_died!({ "class" => "ReferenceComparisonPollJob", "args" => [ job.job_id, 1 ] })
      expect(prediction.reload.state).to eq("running")
    end
  end

  describe "#status_json" do
    it "gives the page the state, reason, counts and the run's provenance" do
      run = JSON.parse(File.read(Rails.root.join("spec/fixtures/helixer_seam/merge_response.json")))["run"]
      prediction = described_class.create!(job: job, state: "completed", lineage: "fungi",
        summary: { "predicted_genes" => 10, "added" => 3 }, run: run)
      json = prediction.status_json
      expect(json).to include(status: "completed", lineage: "fungi", summary: { "predicted_genes" => 10, "added" => 3 })
      expect(json[:run]).to eq(version: "Helixer.py 0.3.7", commit: nil, image: run.dig("build", "image"),
                               wrapper_sha256: "ac5d534c9b3545fde64097c4705bb8e77491b190f2478ffb2b6941c00ca8c00d",
                               model: "fungi_v0.3_a_0100.h5", model_sha256: run.dig("model", "sha256"),
                               gpu: "NVIDIA A10G", flavor: "a10g-large", wall_seconds: 141.0, extra_args: [])
    end
  end

  it "keeps its state to those the page knows" do
    expect { described_class.create!(job: job, state: "queued") }.to raise_error(ActiveRecord::RecordInvalid)
  end
end
