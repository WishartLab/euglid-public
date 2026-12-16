require "rails_helper"
require "rake"

RSpec.describe "benchmarks:identification_manifest" do
  before(:all) { Rails.application.load_tasks unless Rake::Task.task_defined?("benchmarks:identification_manifest") }
  let(:task) { Rake::Task["benchmarks:identification_manifest"] }
  around do |example|
    saved = ENV["OUT"]
    example.run
  ensure
    saved.nil? ? ENV.delete("OUT") : ENV["OUT"] = saved
    Rake::Task["benchmarks:identification_manifest"].reenable
  end

  it "lists each complete reference with both signatures and its taxonomy" do
    create(:genome, accession_number: "GCF_YEAST.1", species: "Saccharomyces cerevisiae", genus: "Saccharomyces",
                    family: "Saccharomycetaceae", order_name: "Saccharomycetales", class_name: "Saccharomycetes",
                    phylum: "Ascomycota", kingdom: "Fungi", sourmash_signature_path: "/data/y/genome.sig",
                    proteome_signature_path: "/data/y/proteome.sig")
    create(:genome, accession_number: "GCF_NOPROT.1", sourmash_signature_path: "/data/n/genome.sig")
    create(:genome, accession_number: "GCF_RETIRED.1", status: "suppressed", sourmash_signature_path: "/data/r/genome.sig",
                    proteome_signature_path: "/data/r/proteome.sig")

    Dir.mktmpdir do |dir|
      ENV["OUT"] = File.join(dir, "identification.json")
      expect { task.invoke }.to output(/Wrote 1 references .*1 without both signatures left out/).to_stdout
      manifest = JSON.parse(File.read(ENV["OUT"]))
      expect(manifest).to include("schema_version" => 1, "kind" => "identification")
      expect(manifest["references"]).to eq([ {
        "accession" => "GCF_YEAST.1", "genome_signature" => "/data/y/genome.sig",
        "proteome_signature" => "/data/y/proteome.sig",
        "lineage" => { "species" => "Saccharomyces cerevisiae", "genus" => "Saccharomyces",
                       "family" => "Saccharomycetaceae", "order" => "Saccharomycetales",
                       "class" => "Saccharomycetes", "phylum" => "Ascomycota", "kingdom" => "Fungi" }
      } ])
      expect(manifest["limitations"]).to eq([ "1 complete references without both signatures are left out." ])
    end
  end
end
