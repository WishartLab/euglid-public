require "rails_helper"
require "rake"

RSpec.describe "variants:references:tool_plan" do
  before(:all) { Rails.application.load_tasks unless Rake::Task.task_defined?("variants:references:tool_plan") }
  after { Rake::Task["variants:references:tool_plan"].reenable }

  def genome(accession, name, organism_id, **ranks)
    create(:genome, accession_number: accession, genome_name: name, species: name, organism_id: organism_id,
                    kingdom: nil, taxonomic_lineage: nil, **ranks)
  end

  def bundle(genome, status: "ready", metadata: {})
    genome.variant_reference_bundles.create!(assembly_accession: genome.accession_number, annotation_release: "r",
                                             status: status, digest: (status == "ready" ? SecureRandom.hex(32) : nil),
                                             preparation: { "source" => "ncbi" }, metadata: metadata)
  end

  let!(:macaque) do
    genome("GCF_000000001.1", "Macaca mulatta", 9544,
           kingdom: "Metazoa", phylum: "Chordata", class_name: "Mammalia", order_name: "Primates")
  end
  let!(:arabidopsis) do
    genome("GCF_000001735.4", "Arabidopsis thaliana", 3702, kingdom: "Viridiplantae", phylum: "Streptophyta",
                                                            class_name: "Magnoliopsida", order_name: "Brassicales")
  end
  let!(:plasmodium) { genome("GCF_000002765.6", "Plasmodium falciparum 3D7", 36_329, phylum: "Apicomplexa") }

  before do
    genome(Grch38Contigs::ASSEMBLY_ACCESSION, "Homo sapiens", 9606, kingdom: "Metazoa", phylum: "Chordata")
    create(:genome, accession_number: "GCF_000000009.1", genome_name: "Retired fern", status: "suppressed")
    bundle(arabidopsis, status: "failed")
    bundle(arabidopsis, metadata: { "known_variants" => "not attached: EVA release 9 has no release for GCA_000001735.2",
                                    "validation" => { "protein_sequences" => 48_186 } })
    bundle(plasmodium, metadata: { "sources" => [ { "name" => "eva" } ],
                                   "known_variants" => "attached: EVA release 9, GCA_000002765.3, 292,972 variants",
                                   "validation" => { "protein_sequences" => 5352 } })
  end

  it "summarizes every complete non-human genome by group and by tool, with the reasons" do
    output = capture_stdout { Rake::Task["variants:references:tool_plan"].invoke }

    expect(output).to start_with("Annotation tools for 3 complete non-human genomes (2 with a ready variant bundle)")
    expect(output).to match(/^Vertebrates\s+1\s+0$/)
    expect(output).to match(/^Land plants\s+1\s+1$/)
    expect(output).to match(/^Protists and other algae\s+1\s+1$/)
    expect(output).not_to include("Homo sapiens", "Retired fern")

    plant = output[/^PlantCaduceus.*?(?=\n\n)/m]
    expect(plant).to include("optional: its failure is recorded, the job finishes")
    expect(plant).to match(/applies\s+1  Arabidopsis thaliana/)
    expect(plant).to match(/not for this genome\s+2  Macaca mulatta, Plasmodium falciparum 3D7/)

    eva = output[/^EVA known variants.*?(?=\n\n)/m]
    expect(eva).to match(/applies\s+1  Plasmodium falciparum 3D7/)
    expect(eva).to match(/unavailable\s+1  Arabidopsis thaliana/)
    expect(eva).to match(/at bundle build\s+1  Vertebrates: 1/)
    expect(output).to match(/^SnpEff \[snpeff\] \(in pipeline, required: its failure fails the job\)/)
  end

  it "flags registry names that match no genome, only over the whole set" do
    output = capture_stdout { Rake::Task["variants:references:tool_plan"].invoke }
    expect(output).to include("alliance: taxid 10090 matches no genome")
    expect(output).not_to include("taxon Magnoliopsida matches no genome")

    Rake::Task["variants:references:tool_plan"].reenable
    ENV["GROUP"] = "vertebrates"
    filtered = capture_stdout { Rake::Task["variants:references:tool_plan"].invoke }
    expect(filtered).to start_with("Annotation tools for 1 complete non-human genome (0 with a ready variant bundle)")
    expect(filtered).not_to include("matches no genome")
  ensure
    ENV.delete("GROUP")
  end

  it "writes one row per genome, each tool's verdict with its reason" do
    Dir.mktmpdir do |tmp|
      path = File.join(tmp, "plan.tsv")
      ENV["OUT"] = path
      capture_stdout { Rake::Task["variants:references:tool_plan"].invoke }
      rows = CSV.read(path, col_sep: "\t", headers: true, quote_char: "\x00")
      expect(rows.size).to eq(3)
      row = rows.find { |r| r["accession"] == "GCF_000000001.1" }
      expect(row["group"]).to eq("Vertebrates")
      expect(row["lineage"]).to eq("Chordata, Mammalia, Primates")
      expect(row["bundle"]).to eq("-")
      expect(row["plantcaduceus"]).to eq("not for this genome: PlantCaduceus is for Magnoliopsida; " \
                                         "this genome is in Vertebrates (Chordata, Mammalia, Primates)")
      expect(row["snpeff"]).to eq("applies")
      expect(rows.find { |r| r["accession"] == "GCF_000001735.4" }["eva"])
        .to start_with("unavailable: bundle ").and end_with(": not attached: EVA release 9 has no release for GCA_000001735.2")
    ensure
      ENV.delete("OUT")
    end
  end

  it "refuses a group it does not know" do
    ENV["GROUP"] = "plants"
    expect { Rake::Task["variants:references:tool_plan"].invoke }.to raise_error(SystemExit)
  ensure
    ENV.delete("GROUP")
  end

  it "writes nothing to the database" do
    expect { capture_stdout { Rake::Task["variants:references:tool_plan"].invoke } }
      .not_to change { [ Genome.maximum(:updated_at), VariantReferenceBundle.maximum(:updated_at), VariantReferenceBundle.count ] }
  end

  def capture_stdout
    original = $stdout
    $stdout = StringIO.new
    yield
    $stdout.string
  ensure
    $stdout = original
  end
end
