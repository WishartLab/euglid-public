require "rails_helper"

# What a deploy would interrupt (DeployReadiness), read by the deploy guard
# through `rake submissions:deploy_check`. Sidekiq's busy set is faked: each
# entry is the [process, thread, work] triple Sidekiq::WorkSet yields.
RSpec.describe DeployReadiness do
  let(:now) { Time.zone.parse("2026-12-14 20:00:00 UTC") }

  def busy(worker, args, queue: "default", started: now - 12.minutes)
    record = instance_double(Sidekiq::JobRecord, display_class: worker, args: args)
    [ "prod:1234:abc", "tid-1", instance_double(Sidekiq::Work, job: record, queue: queue, run_at: started) ]
  end

  def readiness(*work) = described_class.new(work: work, now: now)

  def job(**attributes)
    Job.create!({ job_id: "job_#{SecureRandom.hex(6)}", job_type: :vcf_file, status: :running }.merge(attributes))
  end

  it "is clear when Sidekiq is running nothing" do
    expect(readiness).to be_clear
    expect(readiness.report).to include("Nothing is running that a deploy would interrupt.")
  end

  it "is clear when only short housekeeping jobs are running" do
    check = readiness(busy("ReferenceComparisonPollJob", [ "job_abc" ]), busy("CleanupOldJobsJob", []))

    expect(check).to be_clear
    expect(check.interrupted).to be_empty
  end

  it "is clear while Helixer's workers run, since its Job on Hugging Face outlives a deploy" do
    done = job(job_type: :file, status: :completed)
    workers = HelixerPrediction::WORKERS.map { |name| busy(name, [ done.job_id, 1 ], queue: "helixer") }

    expect(workers.size).to eq(3)
    expect(readiness(*workers)).to be_clear
  end

  it "is blocked by a running submission, and names it with its step and how long it has run" do
    running = job(current_step: "Annotating with VEP", progress: 40)

    check = readiness(busy("VariantIngestJob", [ running.job_id ], queue: "vcf_processing"))

    expect(check).not_to be_clear
    expect(check.report.join("\n")).to include(
      "#{running.job_id} (vcf_file, VariantIngestJob) for 12 min: Annotating with VEP, 40%"
    )
  end

  it "is blocked by an administrator's bulk build, which a restart would start over" do
    check = readiness(busy("ReferenceGenomeJob", [ "GCF_000001405.40", "x" ], queue: "genome_processing_bulk"))

    expect(check).not_to be_clear
    expect(check.report.join("\n")).to include("an administrator's bulk build")
  end

  it "is blocked by any other long job, named by its worker and queue" do
    check = readiness(busy("SomeMaintenanceJob", [ 1 ], queue: "low"))

    expect(check.report.join("\n")).to include("SomeMaintenanceJob for 12 min (queue low)")
  end

  it "lists comparisons on the pipeline host apart, since a deploy lets them finish" do
    remote = job(job_type: :file, comparison_status: "running")

    check = readiness

    expect(check).to be_clear
    expect(check.on_pipeline_host).to eq([ remote ])
    expect(check.report.join("\n")).to include("Comparisons running on the pipeline host (a deploy lets them finish): #{remote.job_id}")
  end

  it "counts submissions still waiting, which start once the deploy is done" do
    job(status: :queued)
    job(status: :pending)

    expect(readiness.report).to include("Submissions waiting in a queue (they start after the deploy): 2")
  end
end
