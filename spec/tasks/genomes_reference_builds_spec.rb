require "rails_helper"
require "rake"

# build_reference_genomes! (lib/tasks/genomes.rake), the loop behind
# genomes:ref_annotations and genomes:annotate_incomplete. The build itself
# (add_reference_genome!) is stubbed; it is one bioservice request.
RSpec.describe "genomes reference build runner" do
  before(:all) do
    Rails.application.load_tasks unless Rake::Task.task_defined?("genomes:ref_annotations")
  end

  before { allow(DatabasePool).to receive(:ensure_at_least!) }

  let(:builds) { Array.new(6) { |i| [ "GCF_00000000#{i}.1", nil ] } }

  # Records how many builds were in flight at once.
  def stub_builds(outcome: :built, delay: 0.1, fail_on: nil)
    in_flight = 0
    peak = 0
    lock = Mutex.new
    allow(self).to receive(:add_reference_genome!) do |accession:, **|
      lock.synchronize { peak = [ peak, in_flight += 1 ].max }
      sleep delay
      lock.synchronize { in_flight -= 1 }
      raise "bioservice reported failure: boom" if accession == fail_on

      outcome
    end
    -> { peak }
  end

  it "keeps PARALLEL blocking builds in flight and tallies them" do
    peak = stub_builds

    tally = nil
    expect { tally = build_reference_genomes!(builds, async: false, parallel: 3) }
      .to output(/Building 6 genome\(s\), 3 at a time/).to_stdout

    expect(peak.call).to eq(3)
    expect(tally).to eq(built: 6)
    expect(DatabasePool).to have_received(:ensure_at_least!).with(7)
  end

  it "counts a failed build and carries on with the rest" do
    stub_builds(fail_on: "GCF_000000002.1")

    tally = nil
    expect { tally = build_reference_genomes!(builds, async: false, parallel: 2) }
      .to output(/\[GCF_000000002\.1\] FAILED: RuntimeError: bioservice reported failure: boom/).to_stderr
      .and output.to_stdout

    expect(tally).to eq(built: 5, failed: 1)
  end

  it "enqueues one after another, leaving the parallelism to the Sidekiq bulk capsule" do
    peak = stub_builds(outcome: :enqueued, delay: 0)

    tally = build_reference_genomes!(builds, async: true, parallel: 4)

    expect(peak.call).to eq(1)
    expect(tally).to eq(enqueued: 6)
    expect(DatabasePool).not_to have_received(:ensure_at_least!)
  end

  it "skips a suppressed genome unless forced" do
    create(:genome, accession_number: "GCF_000340665.2", status: "suppressed", message: "Replaced by GCF_000230855.2")

    expect { expect(add_reference_genome!(accession: "GCF_000340665.2", async: true)).to eq(:skipped) }
      .to output(/\[GCF_000340665\.2\] skipped \(retired: Replaced by GCF_000230855\.2/).to_stdout
    expect(Job.where(reference_accession: "GCF_000340665.2")).to be_empty
  end
end
