require "rails_helper"

# A job error raised while Sidekiq stops is held until Sidekiq requeues the job
# (it raises Sidekiq::Shutdown in the thread), instead of spending a retry.
RSpec.describe SidekiqRequeueOnShutdown do
  subject(:middleware) { described_class.new(poll: 0.01, grace: 0.05) }

  let(:payload) { { "class" => "VariantIngestJob", "jid" => "abc123", "args" => [ "job_0945270fbc2a" ] } }

  after { described_class.reset! }

  it "passes a job that succeeds straight through" do
    expect(middleware.call(nil, payload, "default") { :done }).to eq(:done)
  end

  it "raises a failure at once when no stop is under way, after the short grace" do
    expect { middleware.call(nil, payload, "default") { raise "bcftools failed" } }.to raise_error(RuntimeError, "bcftools failed")
  end

  it "lets Sidekiq::Shutdown through untouched" do
    described_class.shutdown_began!

    expect { middleware.call(nil, payload, "default") { raise Sidekiq::Shutdown } }.to raise_error(Sidekiq::Shutdown)
  end

  it "holds a failure raised during a stop until Sidekiq's Shutdown ends the wait" do
    described_class.shutdown_began!
    allow(middleware).to receive(:logger).and_return(Logger.new(nil))
    worker = Thread.new do
      middleware.call(nil, payload, "default") { raise "decompression was interrupted (signal 15)" }
    rescue Sidekiq::Shutdown
      :requeued
    end

    sleep 0.1
    expect(worker).to be_alive
    worker.raise(Sidekiq::Shutdown)
    expect(worker.value).to eq(:requeued)
  end

  it "holds a failure raised just before the stop is announced" do
    allow(middleware).to receive(:logger).and_return(Logger.new(nil))
    worker = Thread.new do
      middleware.call(nil, payload, "default") { raise "killed by signal 15" }
    rescue Sidekiq::Shutdown
      :requeued
    end

    sleep 0.02
    described_class.shutdown_began!
    sleep 0.1
    expect(worker).to be_alive
    worker.raise(Sidekiq::Shutdown)
    expect(worker.value).to eq(:requeued)
  end
end
