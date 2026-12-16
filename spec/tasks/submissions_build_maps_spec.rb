require "rails_helper"
require "rake"

# submissions:build_maps (lib/tasks/submissions.rake) asks the bioservice to
# build the map of each completed FASTA result saved without one. The
# bioservice is stubbed: what it builds is tested in
# bioservice/tests/test_submission_map.py.
RSpec.describe "submissions:build_maps" do
  before(:all) do
    Rails.application.load_tasks unless Rake::Task.task_defined?("submissions:build_maps")
  end

  let(:task) { Rake::Task["submissions:build_maps"] }
  let(:saved) { completed_job }
  let(:mapped) { completed_job(with_map: true) }

  def completed_job(with_map: false)
    job_id = "job_#{SecureRandom.hex(6)}"
    dir = Rails.root.join("data", "uploads", job_id)
    FileUtils.mkdir_p(dir)
    File.write(dir.join("submission.cgview.json"), "{}") if with_map
    Job.create!(job_id: job_id, job_type: :file, status: :completed, comparison_status: "completed",
                genome_file_path: dir.join("genome.fasta").to_s)
  end

  # The task's own block, once: other task specs load every rake file again,
  # which gives an invoked task one copy of its actions per load.
  def run_task(env = {})
    env.each { |key, value| ENV[key] = value }
    expect { task.actions.first.call(task) }.to output.to_stdout
  ensure
    env.each_key { |key| ENV.delete(key) }
  end

  after do
    [ saved, mapped ].each { |job| FileUtils.rm_rf(Rails.root.join("data", "uploads", job.job_id)) }
  end

  # JOB names this spec's results: a shared test database may hold others.
  let(:ours) { [ saved, mapped ].map(&:job_id).join(",") }

  it "asks the pipeline host to build each missing map from the result's own directory" do
    allow(BioServiceClient).to receive(:post).and_return(
      { "success" => true, "built" => true, "sequences" => 17, "features" => 6_938, "gc_recorded" => false })

    run_task("JOB" => ours)

    expect(BioServiceClient).to have_received(:post).once.with(
      "/process/submission-map",
      { job_id: saved.job_id, upload_dir: BioServiceClient.portable_path(File.dirname(saved.genome_file_path)), force: false },
      url: BioServiceClient.pipeline_url)
  end

  it "rebuilds an existing map only with FORCE=1, and touches nothing on a dry run" do
    allow(BioServiceClient).to receive(:post).and_return({ "success" => true, "built" => true })

    run_task("DRY_RUN" => "1", "JOB" => ours)
    expect(BioServiceClient).not_to have_received(:post)

    run_task("FORCE" => "1", "JOB" => mapped.job_id)
    expect(BioServiceClient).to have_received(:post).once.with(
      "/process/submission-map", hash_including(job_id: mapped.job_id, force: true), url: BioServiceClient.pipeline_url)
  end

  # A map too large for a browser, written before maps were fitted, is fitted
  # in place by the bioservice, which keeps its GC plot.
  it "reports a map the bioservice fitted to what a browser draws" do
    allow(BioServiceClient).to receive(:post).and_return(
      { "success" => true, "fitted" => true, "built" => false, "features" => 154_119 })
    ENV["FORCE"] = "1"
    ENV["JOB"] = mapped.job_id
    expect { task.actions.first.call(task) }
      .to output(/#{mapped.job_id}: fitted \(154119 features drawn\).*Built 0, fitted 1,/m).to_stdout
  ensure
    ENV.delete("FORCE")
    ENV.delete("JOB")
  end

  it "reports a failure and goes on to the next result" do
    other = completed_job
    allow(BioServiceClient).to receive(:post).and_raise(BioServiceClient::Unavailable.new("Bio service unavailable"))

    expect { run_task("JOB" => "#{ours},#{other.job_id}") }.not_to raise_error
    expect(BioServiceClient).to have_received(:post).twice
  ensure
    FileUtils.rm_rf(Rails.root.join("data", "uploads", other.job_id)) if other
  end
end
