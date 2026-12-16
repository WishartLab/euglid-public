require "rails_helper"
require "rake"
require "tmpdir"

# metabolites:prune_unmade_lipids and metabolites:restore_metabolome
# (lib/tasks/metabolites.rake). Which names count is in unmade_lipids_spec.rb.
RSpec.describe "metabolites:prune_unmade_lipids" do
  # An application of its own: the suite loads every task more than once, and a
  # task loaded twice runs its body twice.
  around do |example|
    shared = Rake.application
    Rake.application = Rake::Application.new
    Rake::Task.define_task(:environment)
    silence_warnings { load Rails.root.join("lib/tasks/metabolites.rake") }
    example.run
  ensure
    Rake.application = shared
  end

  let(:genome) { Genome.create!(accession_number: "GCF_000146045.2", species: "Saccharomyces cerevisiae S288C") }
  let(:csv) { File.join(@dir, "removed.csv") }
  let(:dry_csv) { File.join(@dir, "dry.csv") }

  around { |example| Dir.mktmpdir { |dir| @dir = dir; example.run } }

  def metabolite(id, name, **row)
    Metabolome.create!(genome: genome, metabolite: Metabolite.create!(euklid_id: id, name: name), **row)
  end

  def run(task, **env)
    env.each { |key, value| ENV[key.to_s] = value }
    Rake::Task[task].tap(&:reenable).invoke
  ensure
    env.each_key { |key| ENV.delete(key.to_s) }
  end

  def names = genome.metabolomes.reload.map { |row| row.metabolite.name }

  it "removes the lipids yeast cannot make, and puts them back as they were from its CSV" do
    metabolite("Eug000001", "DG(16:1(9Z)/22:6(4Z,7Z,10Z,13Z,16Z,19Z)/0:0)", predicted: true, confidence: "low", reference: "HMDB")
    metabolite("Eug000002", "PC(36:2)")
    metabolite("Eug000003", "Ergosterol")

    expect { run("metabolites:prune_unmade_lipids", ACCESSION: genome.accession_number, OUT: dry_csv) }.to output(/1 of 3 .*dry run/m).to_stdout
    expect(names.size).to eq(3)

    expect { run("metabolites:prune_unmade_lipids", ACCESSION: genome.accession_number, OUT: csv, APPLY: "1") }.to output(/removed 1/).to_stdout
    expect(names).to contain_exactly("PC(36:2)", "Ergosterol")

    expect { run("metabolites:prune_unmade_lipids", ACCESSION: genome.accession_number, OUT: csv, APPLY: "1") }
      .to raise_error(SystemExit).and output(/only record of an earlier prune/).to_stderr

    expect { run("metabolites:restore_metabolome", FILE: csv) }.to output(/restored 1/).to_stdout
    restored = genome.metabolomes.joins(:metabolite).find_by!(metabolites: { euklid_id: "Eug000001" })
    expect(restored).to have_attributes(predicted: true, confidence: "low", reference: "HMDB")
  end
end
