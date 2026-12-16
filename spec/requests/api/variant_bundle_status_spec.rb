require "rails_helper"

# C6: a genome page says whether VCFs from that genome can be annotated. Bundles
# are built for every complete genome by `rake variants:references:add_all`, so a
# visitor has nothing to request.
RSpec.describe "Variant bundle status", type: :request do
  let(:genome) { Genome.create!(accession_number: "GCF_000182925.2", genome_name: "Neurospora crassa", status: "complete") }

  def state = JSON.parse(response.body)

  it "reports none, building, then the ready bundle" do
    get "/api/genomes/#{genome.accession_number}/variant_bundle"
    expect(state).to eq("status" => "none")

    bundle = genome.variant_reference_bundles.create!(assembly_accession: genome.accession_number,
                                                      annotation_release: "test", status: "building",
                                                      preparation: { "source" => "ncbi" })
    get "/api/genomes/#{genome.accession_number}/variant_bundle"
    expect(state).to eq("status" => "building", "bundle_id" => bundle.id)

    manifest = Rails.root.join("tmp", "variant_bundle_status_manifest.json")
    File.write(manifest, "{}")
    bundle.update!(status: "ready", digest: "a" * 64, manifest_path: manifest.to_s,
                   metadata: { "sources" => [ { "name" => "eva" } ] })
    get "/api/genomes/#{genome.accession_number}/variant_bundle"
    expect(state).to include("status" => "available", "bundle_id" => bundle.id, "sources" => [ "eva" ])
  ensure
    FileUtils.rm_f(manifest) if manifest
  end

  it "keeps human and unbuilt genomes out" do
    human = Genome.create!(accession_number: Grch38Contigs::ASSEMBLY_ACCESSION, status: "complete", organism_id: 9606)
    get "/api/genomes/#{human.accession_number}/variant_bundle"
    expect(state).to include("status" => "ineligible")

    pending_genome = Genome.create!(accession_number: "GCF_000002945.2", status: "processing")
    get "/api/genomes/#{pending_genome.accession_number}/variant_bundle"
    expect(state["reason"]).to include("not built yet")
  end

  it "no longer takes requests" do
    expect { Rails.application.routes.recognize_path("/api/genomes/#{genome.accession_number}/variant_bundle_request", method: :post) }
      .to raise_error(ActionController::RoutingError)
  end

  it "marks a request made before add_all fulfilled when its bundle is built" do
    VariantReferenceRequest.create!(genome: genome, status: "requested", request_count: 2,
                                    first_requested_at: 1.day.ago, last_requested_at: 1.hour.ago)
    bundle = genome.variant_reference_bundles.create!(assembly_accession: genome.accession_number,
                                                      annotation_release: "test", preparation: { "source" => "ncbi" })
    allow(BioServiceClient).to receive(:import_variant_reference).and_return(
      "success" => true, "annotation_release" => "NCBI RefSeq 2025", "preparation" => { "organism" => "Neurospora crassa", "taxonomy_id" => 367110 },
      "known_variants" => "attached: EVA release 9, GCA_000182925.2, 12 variants")
    allow(BioServiceClient).to receive(:prepare_variant_reference).and_return(
      "success" => true, "manifest_path" => "/nonexistent/manifest.json", "digest" => "a" * 64,
      "metadata" => { "sources" => [ { "name" => "eva" } ] })
    bundle.update!(preparation: { "source" => "ncbi", "known_variants" => "eva" })

    VariantReferencePrepareJob.new.perform(bundle.id)

    expect(VariantReferenceRequest.find_by(genome: genome).status).to eq("fulfilled")
    # The import's EVA outcome is kept beside the build's own metadata.
    expect(bundle.reload.metadata).to eq("sources" => [ { "name" => "eva" } ],
                                         "known_variants" => "attached: EVA release 9, GCA_000182925.2, 12 variants")
  end

  it "sends the EVA choice with the import" do
    bundle, = VariantReferenceImporter.register(genome.accession_number, known_variants: "eva")
    expect(BioServiceClient).to receive(:post)
      .with("/variants/eukaryote/reference-inputs",
            { bundle_id: bundle.id, assembly_accession: genome.accession_number, known_variants: "eva" }, url: anything)

    BioServiceClient.import_variant_reference(bundle)
  end
end
