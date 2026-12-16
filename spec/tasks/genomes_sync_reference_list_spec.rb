require "rails_helper"
require "rake"
require "tmpdir"

# genomes:sync_reference_list (lib/tasks/genomes.rake) end to end against a
# temporary genomes tree. The decisions themselves are covered in
# reference_list_reconciler_spec.rb and the moves in genome_suppression_spec.rb.
RSpec.describe "genomes:sync_reference_list" do
  before(:all) do
    Rails.application.load_tasks unless Rake::Task.task_defined?("genomes:sync_reference_list")
  end

  let(:task) { Rake::Task["genomes:sync_reference_list"] }

  around do |example|
    Dir.mktmpdir do |dir|
      @dir = File.realpath(dir)
      @genomes = File.join(@dir, "genomes")
      FileUtils.mkdir_p(@genomes)
      example.run
    end
  end

  def list_file(*accessions)
    path = File.join(@dir, "references.tsv")
    rows = [ "Assembly Accession\tAssembly Paired Assembly Accession\tOrganism Taxonomic ID" ]
    accessions.each { |acc, taxid| rows << "#{acc}\t\t#{taxid}" }
    File.write(path, rows.join("\n") + "\n")
    path
  end

  def genome_in_tree(accession, **attrs)
    folder = File.join(@genomes, "plants", accession)
    FileUtils.mkdir_p(folder)
    File.write(File.join(folder, "cgview.json.gz"), "map")
    create(:genome, accession_number: accession, cgview_json_path: File.join(folder, "cgview.json.gz"), **attrs)
  end

  # The task's own block, once: other task specs load every rake file again.
  def run_task(env)
    env.merge("GENOMES_DIR" => @genomes).each { |key, value| ENV[key] = value }
    task.actions.first.call(task)
  ensure
    env.merge("GENOMES_DIR" => nil).each_key { |key| ENV.delete(key) }
  end

  it "retires what is off the list, defers a complete genome whose replacement is unbuilt, and writes the build list" do
    kept = genome_in_tree("GCF_000001405.40")
    gone = genome_in_tree("GCF_003254725.2")
    seeded = create(:genome, accession_number: "GCF_000150535.2", status: "reference")
    waiting = genome_in_tree("GCF_000208745.1", organism_id: 3641)
    others = Array.new(3) { |i| genome_in_tree("GCF_00000000#{i}.1") }
    missing_csv = File.join(@dir, "missing.csv")
    list = list_file([ "GCF_000001405.40", "9606" ], [ "GCF_053813885.1", "3641" ], *others.map { |g| [ g.accession_number ] })

    expect { run_task("REFERENCES" => list, "MISSING_CSV" => missing_csv) }.to output(/Retired: 2, deferred: 1, failed: 0/).to_stdout

    expect(kept.reload.status).to eq("complete")
    expect(gone.reload).to have_attributes(status: "suppressed", message: "Not on the reference list")
    expect(File.exist?(File.join(@dir, "genomes-suppressed", "plants", "GCF_003254725.2", "cgview.json.gz"))).to be(true)
    expect(seeded.reload.status).to eq("suppressed")
    expect(waiting.reload).to have_attributes(status: "complete", superseded_by: "GCF_053813885.1")
    expect(CSV.read(missing_csv, headers: true).map(&:to_h)).to eq([ { "Accession" => "GCF_053813885.1", "Paired" => nil, "Status" => nil } ])
  end

  it "changes nothing on a dry run" do
    gone = genome_in_tree("GCF_003254725.2")
    keep = Array.new(2) { |i| genome_in_tree("GCF_00000000#{i}.1") }

    expect { run_task("REFERENCES" => list_file(*keep.map { |g| [ g.accession_number ] }), "DRY_RUN" => "1") }
      .to output(/\[GCF_003254725\.2\] would retire/).to_stdout

    expect(gone.reload.status).to eq("complete")
    expect(Dir.exist?(File.join(@dir, "genomes-suppressed"))).to be(false)
  end

  it "refuses a list that would retire most complete genomes" do
    3.times { |i| genome_in_tree("GCF_00000000#{i}.1") }

    expect { run_task("REFERENCES" => list_file([ "GCF_000000000.1" ])) }
      .to raise_error(SystemExit)
      .and output(/2 of 3 complete genomes/).to_stderr
      .and output(/REFERENCE LIST SYNC/).to_stdout
    expect(Genome.where(status: "suppressed")).to be_empty
  end
end
