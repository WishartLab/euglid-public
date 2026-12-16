require "rails_helper"
require "rake"

RSpec.describe "genomes:verify_references" do
  before(:all) { Rails.application.load_tasks unless Rake::Task.task_defined?("genomes:verify_references") }
  let(:task) { Rake::Task["genomes:verify_references"] }
  let!(:genome) { create(:genome, assembly_stats: { "total_number_of_chromosomes" => 16 }) }
  around do |example|
    keys = %w[ACCESSION REFRESH MARK_FAILED REBUILD ASYNC LIMIT]
    saved = ENV.to_h.slice(*keys)
    keys.each { |key| ENV.delete(key) }
    example.run
  ensure
    keys.each { |key| ENV.delete(key) }
    saved.each { |key, value| ENV[key] = value }
    Rake::Task["genomes:verify_references"].reenable
  end

  it "quarantines a zero-chromosome reference and exits nonzero" do
    ENV["MARK_FAILED"] = "1"
    expect { task.invoke }.to raise_error(SystemExit)
    expect(genome.reload.status).to eq("failed")
  end

  it "does not hide a failed synchronous rebuild behind REBUILD=1" do
    ENV["REBUILD"] = "1"
    allow(TOPLEVEL_BINDING.eval("self")).to receive(:add_reference_genome!).and_raise("build tool failed")
    expect { task.invoke }.to raise_error(SystemExit)
    expect(genome.reload.status).to eq("failed")
  end
end
