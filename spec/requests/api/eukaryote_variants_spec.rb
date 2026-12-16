require "rails_helper"
require "tmpdir"

RSpec.describe "Eukaryote variant submissions", type: :request do
  include EukaryoteArtifactHelpers
  around do |example|
    Dir.mktmpdir("eukaryote_requests") do |dir|
      @root = dir
      example.run
    end
  end
  let(:bundle) { reference_bundle(@root) }
  let(:job) { Job.create!(job_type: :eukaryote_vcf, status: :completed, variant_reference_bundle: bundle, claim_digest: claim_as!) }

  it "lists reference readiness without disclosing preparation paths" do
    bundle
    get "/api/variant_references"
    expect(response).to have_http_status(:ok)
    expect(response.parsed_body["references"].first).to include("available" => true, "annotation_release" => "test-1")
    expect(response.body).not_to include(@root, "manifest_path", "preparation")
  end

  it "sends the genome's common and other names so the form can search by them" do
    bundle.genome.update_columns(common_name: "pea", species: "Lathyrus oleraceus",
                                 other_names: "Pisum sativum\n\ngarden pea\nPisum sativum\n")

    get "/api/variant_references"

    expect(response.parsed_body["references"].first).to include(
      "common_name" => "pea", "species" => "Lathyrus oleraceus", "other_names" => [ "Pisum sativum", "garden pea" ])
  end

  it "leaves the name keys out for a genome without them" do
    bundle.genome.update_columns(common_name: nil, other_names: nil)

    get "/api/variant_references"

    expect(response.parsed_body["references"].first.keys).not_to include("common_name", "other_names")
  end

  it "counts each bundle's genetic codes rather than listing every contig" do
    contigs = (1..3_000).to_h { |n| [ "NW_#{n}", n == 1 ? "Vertebrate_Mitochondrial" : "Standard" ] }
    reference_bundle(@root).update_columns(metadata: { "organism" => "Goat", "validation" => {
      "protein_check" => "passed", "genetic_codes" => contigs } })

    get "/api/variant_references"

    validation = response.parsed_body["references"].first["validation"]
    expect(validation).to eq("protein_check" => "passed",
                             "genetic_codes" => { "Standard" => 2_999, "Vertebrate_Mitochondrial" => 1 })
    expect(response.body.bytesize).to be < 2_000
  end

  it "counts a long list of shared sequences in a source's description and keeps a short one" do
    long = (21..8_330).map { |n| "LWLT0100#{n.to_s.rjust(4, "0")}.1" }
    goat = "EVA for GCA_001704415.1; only the sequences the two share are used, matched by accession " \
           "(CM004562.1, GU295658.1, #{long.join(", ")}): 56,450,733 kept; left out 4 ref differs"
    pombe = "EVA for GCA_000002945.2; matched by accession (CU329670.1, CU329671.1, CU329672.1): 258,784 kept"
    reference_bundle(@root).update_columns(metadata: { "organism" => "Goat", "sources" => [
      { "name" => "eva", "version" => "EVA release 9, GCA_001704415.1", "description" => goat },
      { "name" => "other", "version" => "1", "description" => pombe } ] })

    get "/api/variant_references"

    sources = response.parsed_body["references"].first["sources"]
    expect(sources.map { |source| source["description"] }).to eq([
      "EVA for GCA_001704415.1; only the sequences the two share are used, matched by accession " \
      "(8,312 sequences): 56,450,733 kept; left out 4 ref differs", pombe ])
    expect(sources.first).to include("name" => "eva", "version" => "EVA release 9, GCA_001704415.1")
    expect(response.body.bytesize).to be < 2_000
  end

  it "advertises and enforces the same configured upload limit" do
    allow(ENV).to receive(:fetch).and_call_original
    allow(ENV).to receive(:fetch).with("MAX_VCF_UPLOAD_BYTES", anything).and_return("128")
    bundle
    get "/api/variant_references"
    expect(response.parsed_body["max_upload_bytes"]).to eq(128)
    file = File.join(@root, "large.vcf.gz")
    File.binwrite(file, "\x1F\x8B".b + ("x" * 127))
    expect do
      post "/api/jobs/eukaryote_vcf", params: { reference_bundle_id: bundle.id,
        selected_file: Rack::Test::UploadedFile.new(file, "application/gzip") }
    end.not_to change(Job, :count)
    expect(response).to have_http_status(:content_too_large)
    expect(response.parsed_body["error"]).to include("128 bytes")
  end

  it "advertises the record cap the pipeline enforces" do
    allow(ENV).to receive(:fetch).and_call_original
    allow(ENV).to receive(:fetch).with("EUKARYOTE_VCF_MAX_RECORDS", anything).and_return("5000")
    bundle
    get "/api/variant_references"
    expect(response.parsed_body["max_records"]).to eq(5000)
  end

  it "refuses a plain VCF by name, and plain bytes under a .gz name, before any job exists" do
    text = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
    plain = File.join(@root, "plain.vcf")
    File.write(plain, text)
    expect do
      post "/api/jobs/eukaryote_vcf", params: { reference_bundle_id: bundle.id,
        selected_file: Rack::Test::UploadedFile.new(plain, "text/plain") }
    end.not_to change(Job, :count)
    expect(response).to have_http_status(:bad_request)
    expect(response.parsed_body["error"]).to include("Upload the VCF compressed")

    disguised = File.join(@root, "disguised.vcf.gz")
    File.write(disguised, text)
    expect do
      post "/api/jobs/eukaryote_vcf", params: { reference_bundle_id: bundle.id,
        selected_file: Rack::Test::UploadedFile.new(disguised, "application/gzip") }
    end.not_to change(Job, :count)
    expect(response).to have_http_status(:unprocessable_content)
    expect(response.parsed_body["error"]).to start_with("disguised.vcf.gz is not compressed.")
  end

  it "takes the one VCF out of a ZIP, and says why a ZIP with two is refused" do
    allow(EukaryoteVcfJob).to receive(:perform_async)
    text = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
    post "/api/jobs/eukaryote_vcf", params: { reference_bundle_id: bundle.id,
      selected_file: zip_upload({ "arabidopsis.vcf" => text }, original_filename: "arabidopsis.zip") }
    expect(response).to have_http_status(:created)
    created = Job.find_by!(job_id: response.parsed_body.fetch("job_id"))
    expect(File.basename(created.genome_file_path)).to eq("variants.vcf")
    expect(File.read(created.genome_file_path)).to eq(text)

    expect do
      post "/api/jobs/eukaryote_vcf", params: { reference_bundle_id: bundle.id,
        selected_file: zip_upload({ "a.vcf" => text, "b.vcf" => text }, original_filename: "two.zip") }
    end.not_to change(Job, :count)
    expect(response).to have_http_status(:unprocessable_content)
    expect(response.parsed_body["error"]).to include("two.zip holds more than one VCF")
  end

  it "explains empty uploads without calling them too large" do
    file = File.join(@root, "empty.vcf.gz")
    File.write(file, "")
    post "/api/jobs/eukaryote_vcf", params: { reference_bundle_id: bundle.id,
      selected_file: Rack::Test::UploadedFile.new(file, "text/plain") }
    expect(response).to have_http_status(:bad_request)
    expect(response.parsed_body["error"]).to include("nonempty")
  end

  it "creates an owned job on the separate worker and pins its reference" do
    allow(EukaryoteVcfJob).to receive(:perform_async)
    allow(VariantIngestJob).to receive(:perform_async)
    file = File.join(@root, "sample.vcf.gz")
    File.binwrite(file, ActiveSupport::Gzip.compress("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"))
    post "/api/jobs/eukaryote_vcf", params: { reference_bundle_id: bundle.id,
      selected_file: Rack::Test::UploadedFile.new(file, "application/gzip"), sources: [ "known" ] }
    expect(response).to have_http_status(:created)
    created = Job.find_by!(job_id: response.parsed_body.fetch("job_id"))
    expect(created.variant_reference_bundle).to eq(bundle)
    expect(created.claim_digest).to be_present
    expect(created.eukaryote_options).to eq("sources" => [ "known" ])
    expect(EukaryoteVcfJob).to have_received(:perform_async).with(created.job_id)
    expect(VariantIngestJob).not_to have_received(:perform_async)
    get "/api/jobs/#{created.job_id}"
    expect(response).to have_http_status(:ok)
  ensure
    JobArtifacts.remove!(created) if created
  end

  it "lists only each assembly's newest usable bundle, for genomes in the catalogue" do
    older = bundle
    newer = VariantReferenceBundle.create!(genome: older.genome, assembly_accession: older.assembly_accession,
      annotation_release: "test-2", status: "ready", digest: "b" * 64, manifest_path: older.manifest_path,
      metadata: older.metadata, created_at: older.created_at + 1.day)
    # A rebuild still in progress, or one that failed, is not offered beside the ready one.
    VariantReferenceBundle.create!(genome: older.genome, assembly_accession: older.assembly_accession,
      annotation_release: "test-3", status: "building", created_at: older.created_at + 2.days)
    VariantReferenceBundle.create!(genome: older.genome, assembly_accession: older.assembly_accession,
      annotation_release: "test-4", status: "failed", created_at: older.created_at + 3.days)
    missing = File.join(@root, "gone.json")
    vanished = create(:genome, accession_number: "GCF_000002945.2")
    VariantReferenceBundle.create!(genome: vanished, assembly_accession: "GCF_000002945.2", annotation_release: "x",
      status: "ready", digest: "c" * 64, manifest_path: missing)
    suppressed = create(:genome, accession_number: "GCF_000001735.4", status: GenomeSuppression::STATUS)
    VariantReferenceBundle.create!(genome: suppressed, assembly_accession: "GCF_000001735.4", annotation_release: "y",
      status: "ready", digest: "d" * 64, manifest_path: older.manifest_path)

    get "/api/variant_references"

    listed = response.parsed_body["references"].map { |reference| reference.values_at("id", "status", "available") }
    expect(listed).to eq([ [ newer.id, "ready", true ] ])
  end

  it "keeps a retired bundle readable for the jobs that used it" do
    job
    bundle.update!(status: "retired")
    get "/api/variant_references"
    expect(response.parsed_body["references"]).to eq([])
    expect(bundle.reload).to be_usable
  end

  it "rejects unavailable references and arbitrary sources before creating a job" do
    bundle.update!(status: "retired")
    expect { post "/api/jobs/eukaryote_vcf", params: { reference_bundle_id: bundle.id } }.not_to change(Job, :count)
    expect(response).to have_http_status(:bad_request)
  end

  it "serves owner pages and details from the bioservice with private cache policy" do
    publish_eukaryote_artifacts(job, @root)
    calls = stub_eukaryote_results(
      "rows" => { "variants" => [ { "ordinal" => 0, "position" => 4 } ] },
      "detail" => { "ordinal" => 0, "calls" => {} },
      "position" => { "ordinal" => 0, "page" => 0 })
    get "/api/eukaryote_variants/#{job.job_id}/page", params: { page: 3 }
    expect(response).to have_http_status(:ok)
    expect(response.parsed_body["variants"].first["position"]).to eq(4)
    expect(response.headers["Cache-Control"]).to include("no-store")
    get "/api/eukaryote_variants/#{job.job_id}/detail/0"
    expect(response.parsed_body).to include("calls" => {})
    get "/api/eukaryote_variants/#{job.job_id}/position/0"
    expect(response.parsed_body).to eq("ordinal" => 0, "page" => 0)
    expect(calls.map { |call| [ call[:op], call[:filters], call[:params] ] }).to eq(
      [ [ "rows", {}, { page: 3 } ], [ "detail", {}, { ordinal: 0 } ], [ "position", {}, { ordinal: 0 } ] ])
    get "/api/eukaryote_variants/#{job.job_id}/download", params: { kind: "manifest" }
    expect(response.body).not_to include("/private/reference.fa")
    expect(response.parsed_body["research_use_notice"]).to eq(VariantResearchUse::EUKARYOTE)
    expect(response.parsed_body).not_to include("tables")
  end

  it "reads the whole result's summary and density from its files, without the bioservice" do
    publish_eukaryote_map(job, @root, count: 4)
    expect(BioServiceClient).not_to receive(:eukaryote_result)
    get "/api/eukaryote_variants/#{job.job_id}"
    expect(response.parsed_body).to include("total" => 4, "upgrading" => false,
      "map" => { "gene_count" => 2, "affected_genes" => 1, "unmapped_gene_annotations" => 0 })
    get "/api/eukaryote_variants/#{job.job_id}/density"
    expect(response.parsed_body["I"].first).to eq(4)
  end

  it "denies every read and selection write for a foreign job" do
    publish_eukaryote_artifacts(job, @root)
    job.update!(claim_digest: foreign_claim_digest)
    [ "", "/page", "/detail/0", "/position/0", "/density", "/download", "/genome_map", "/selections/1" ].each do |suffix|
      get "/api/eukaryote_variants/#{job.job_id}#{suffix}"
      expect(response).to have_http_status(:not_found)
    end
    post "/api/eukaryote_variants/#{job.job_id}/selections", params: { filters: {} }
    expect(response).to have_http_status(:not_found)
    post "/api/eukaryote_variants/#{job.job_id}/selections/1/export"
    expect(response).to have_http_status(:not_found)
  end

  # A published example is there to be tried: its visitors read it and save
  # filters, but a filtered VCF writes files and stays with the submitter.
  it "lets a visitor filter the published example but not export from it" do
    publish_eukaryote_artifacts(job, @root)
    job.update!(claim_digest: foreign_claim_digest)
    allow(ExampleResult).to receive(:public_job?).and_call_original
    allow(ExampleResult).to receive(:public_job?).with(job).and_return(true)

    get "/api/eukaryote_variants/#{job.job_id}"
    expect(response).to have_http_status(:ok)
    post "/api/eukaryote_variants/#{job.job_id}/selections", params: { filters: { impact: "HIGH" } }
    expect(response).to have_http_status(:created)
    selection = response.parsed_body["id"]
    get "/api/eukaryote_variants/#{job.job_id}/selections/#{selection}"
    expect(response).to have_http_status(:ok)
    post "/api/eukaryote_variants/#{job.job_id}/selections/#{selection}/export"
    expect(response).to have_http_status(:not_found)
  end

  it "saves a typed selection once, ready at once, and reuses its identifier" do
    publish_eukaryote_artifacts(job, @root)
    ids = Array.new(2) do
      post "/api/eukaryote_variants/#{job.job_id}/selections", params: { filters: { impact: "HIGH", pass_only: "false" } }
      expect(response).to have_http_status(:created)
      expect(response.parsed_body).to include("status" => "completed", "export" => { "status" => "none", "error" => nil })
      response.parsed_body["id"]
    end
    expect(ids.uniq.size).to eq(1)
    expect(job.eukaryote_variant_selections.sole.filters).to eq("impact" => "HIGH", "pass_only" => false)
  end

  it "narrows every read by a saved selection's filters" do
    publish_eukaryote_map(job, @root, count: 4)
    selection = job.eukaryote_variant_selections.create!(filter_digest: "d", filters: { "impact" => "HIGH", "pass_only" => false })
    calls = stub_eukaryote_results(
      "summary" => { "total" => 2, "pages" => 1, "counts" => { "impact" => { "HIGH" => 2 } },
                     "map" => { "gene_count" => 2, "affected_genes" => 1, "unmapped_gene_annotations" => 0 } },
      "rows" => { "variants" => [] }, "density" => { "I" => [ 2 ] },
      "map/variants" => { "count" => 0, "truncated" => false, "columns" => {} })
    get "/api/eukaryote_variants/#{job.job_id}", params: { selection_id: selection.id }
    expect(response.parsed_body).to include("total" => 2, "pages" => 1, "filters" => { "impact" => "HIGH", "pass_only" => false })
    get "/api/eukaryote_variants/#{job.job_id}/page", params: { selection_id: selection.id }
    get "/api/eukaryote_variants/#{job.job_id}/density", params: { selection_id: selection.id }
    expect(response.parsed_body).to eq("I" => [ 2 ])
    get "/api/eukaryote_variants/#{job.job_id}/map/manifest", params: { selection_id: selection.id }
    expect(response.parsed_body["total_variant_count"]).to eq(2)
    expect(response.parsed_body.dig("impacts", "counts")).to include("HIGH" => 2, "MODIFIER" => 0)
    get "/api/eukaryote_variants/#{job.job_id}/map/variants/default", params: { selection_id: selection.id }
    # The false switch is dropped: the bioservice's filter model reads absence as off.
    expect(calls.map { |call| call[:filters] }.uniq).to eq([ { "impact" => "HIGH" } ])
    expect(calls.map { |call| call[:op] }).to eq(%w[summary rows density summary map/variants])
  end

  it "saves the legend's impact tiers in legend order, and every tier as no filter" do
    publish_eukaryote_artifacts(job, @root)
    post "/api/eukaryote_variants/#{job.job_id}/selections", params: { filters: { impacts: %w[MODIFIER HIGH] } }
    expect(response).to have_http_status(:created)
    expect(response.parsed_body["filters"]).to eq("impacts" => %w[HIGH MODIFIER])

    post "/api/eukaryote_variants/#{job.job_id}/selections", params: { filters: { impacts: %w[LOW HIGH MODIFIER MODERATE] } }
    expect(response.parsed_body["filters"]).to eq({})

    [ { impacts: [ "pathogenic" ] }, { impacts: [ "" ] }, { impacts: { a: "HIGH" } } ].each do |filters|
      post "/api/eukaryote_variants/#{job.job_id}/selections", params: { filters: filters }
      expect(response).to have_http_status(:bad_request)
    end
    expect { EukaryoteVariantSelection.normalize_filters("impacts" => []) }.to raise_error(ArgumentError, /at least one/)
    expect { EukaryoteVariantSelection.normalize_filters("impacts" => [ "HIGH", 1 ]) }.to raise_error(ArgumentError)
  end

  it "counts the legend without its own tiers and names chromosomes from the bundle's report" do
    publish_eukaryote_map(job, @root, count: 4)
    report = [ { "refseqAccession" => "NC_1", "genbankAccession" => "CP_1", "sequenceName" => "I", "chrName" => "I",
                 "role" => "assembled-molecule" },
               { "refseqAccession" => "NW_9", "sequenceName" => "II", "chrName" => "na", "role" => "unplaced-scaffold" } ]
    File.write(File.join(@root, "sequence_report.jsonl"), report.map(&:to_json).join("\n"))
    selection = job.eukaryote_variant_selections.create!(filter_digest: "d", filters: { "impacts" => [ "HIGH" ], "gene" => "g1" })
    calls = stub_eukaryote_results("summary" => lambda { |_job, filters, _params|
      high_only = filters.key?("impacts")
      { "total" => high_only ? 2 : 4, "counts" => { "impact" => high_only ? { "HIGH" => 2 } : { "HIGH" => 2, "MODIFIER" => 2 } },
        "map" => { "gene_count" => 2, "affected_genes" => 1, "unmapped_gene_annotations" => 0 } }
    })

    get "/api/eukaryote_variants/#{job.job_id}/map/manifest", params: { selection_id: selection.id }

    expect(response.parsed_body["total_variant_count"]).to eq(2)
    expect(response.parsed_body.dig("impacts", "counts")).to include("HIGH" => 2, "MODIFIER" => 2)
    expect(response.parsed_body["contig_names"]).to eq("I" => "I")
    expect(calls.map { |call| call[:filters] }).to eq([ { "impacts" => [ "HIGH" ], "gene" => "g1" }, { "gene" => "g1" } ])
  end

  it "names no chromosomes when the bundle's report is missing or unreadable" do
    publish_eukaryote_map(job, @root)
    get "/api/eukaryote_variants/#{job.job_id}/map/manifest"
    expect(response.parsed_body["contig_names"]).to eq({})
    File.write(File.join(@root, "sequence_report.jsonl"), "{\"role\": \"assembled-molecule\"")
    get "/api/eukaryote_variants/#{job.job_id}/map/manifest"
    expect(response.parsed_body["contig_names"]).to eq({})
  end

  it "rejects command-like filters, unknown samples, and invalid pages" do
    publish_eukaryote_artifacts(job, @root)
    [ { command: "anything" }, { sample: "unknown" }, { start: "1" }, { impact: "pathogenic" } ].each do |filters|
      post "/api/eukaryote_variants/#{job.job_id}/selections", params: { filters: filters }
      expect(response).to have_http_status(:bad_request)
    end
    get "/api/eukaryote_variants/#{job.job_id}/page", params: { page: "../secret" }
    expect(response).to have_http_status(:bad_request)
    get "/api/eukaryote_variants/#{job.job_id}/page", params: { page: -1 }
    expect(response).to have_http_status(:bad_request)
  end

  it "caps saved selections per submission, making room from the least recently used without a filtered VCF" do
    publish_eukaryote_artifacts(job, @root)
    stub_const("Api::EukaryoteVariantsController::SAVED_SELECTION_LIMIT", 2)
    save = lambda do |impact|
      post "/api/eukaryote_variants/#{job.job_id}/selections", params: { filters: { impact: impact } }
      response.parsed_body["id"]
    end
    high = save.call("HIGH")
    travel 1.minute do
      save.call("MODERATE")
    end
    travel 2.minutes do
      # Reusing HIGH makes MODERATE the least recently used.
      expect(save.call("HIGH")).to eq(high)
    end
    travel 3.minutes do
      save.call("LOW")
      expect(response).to have_http_status(:created)
    end
    expect(job.eukaryote_variant_selections.map { |record| record.filters["impact"] }).to contain_exactly("HIGH", "LOW")

    job.eukaryote_variant_selections.update_all(export_status: "completed")
    post "/api/eukaryote_variants/#{job.job_id}/selections", params: { filters: { impact: "MODIFIER" } }
    expect(response).to have_http_status(:too_many_requests)
  end

  it "prepares a selection's filtered VCF once, and serves it only when written" do
    path = publish_eukaryote_artifacts(job, @root)
    selection = job.eukaryote_variant_selections.create!(filter_digest: "d", filters: { "impact" => "HIGH" })
    allow(EukaryoteVariantExportJob).to receive(:perform_async)
    get "/api/eukaryote_variants/#{job.job_id}/download", params: { kind: "vcf", selection_id: selection.id }
    expect(response).to have_http_status(:conflict)
    expect(response.parsed_body["error"]).to include("Prepare the filtered VCF")
    2.times do
      post "/api/eukaryote_variants/#{job.job_id}/selections/#{selection.id}/export"
      expect(response).to have_http_status(:accepted)
      expect(response.parsed_body.dig("export", "status")).to eq("queued")
    end
    expect(EukaryoteVariantExportJob).to have_received(:perform_async).once

    export = File.join(File.dirname(path), "exports", "selection_#{selection.id}.vcf.gz")
    FileUtils.mkdir_p(File.dirname(export))
    File.write(export, "filtered")
    File.write("#{export}.csi", "index")
    selection.update!(export_status: "completed", export_path: export)
    get "/api/eukaryote_variants/#{job.job_id}/download", params: { kind: "vcf", selection_id: selection.id }
    expect(response).to have_http_status(:ok)
    expect(response.body).to eq("filtered")
    expect(response.headers["Content-Disposition"]).to include("#{job.job_id}.selection_#{selection.id}.vcf.gz")
    get "/api/eukaryote_variants/#{job.job_id}/selections/#{selection.id}"
    expect(response.parsed_body.dig("export", "status")).to eq("completed")

    # A path outside the job's result directory is never served, whatever the row says.
    outside = File.join(@root, "foreign.vcf.gz")
    File.write(outside, "foreign")
    File.write("#{outside}.csi", "index")
    selection.update!(export_path: outside)
    get "/api/eukaryote_variants/#{job.job_id}/download", params: { kind: "vcf", selection_id: selection.id }
    expect(response).to have_http_status(:conflict)
  end

  it "makes a failed export enqueue retryable" do
    publish_eukaryote_artifacts(job, @root)
    selection = job.eukaryote_variant_selections.create!(filter_digest: "d", filters: { "impact" => "HIGH" })
    allow(EukaryoteVariantExportJob).to receive(:perform_async).and_raise(IOError, "queue unavailable")
    post "/api/eukaryote_variants/#{job.job_id}/selections/#{selection.id}/export"
    expect(response).to have_http_status(:service_unavailable)
    expect(selection.reload.export_status).to eq("failed")
    allow(EukaryoteVariantExportJob).to receive(:perform_async)
    post "/api/eukaryote_variants/#{job.job_id}/selections/#{selection.id}/export"
    expect(response).to have_http_status(:accepted)
    expect(selection.reload.export_status).to eq("queued")
  end

  it "upgrades a result published as JSON pages once, and says so while it runs" do
    publish_eukaryote_map(job, @root, count: 4, schema: 1)
    allow(Rails).to receive(:cache).and_return(ActiveSupport::Cache::MemoryStore.new)
    allow(EukaryoteResultUpgradeJob).to receive(:perform_async)
    expect(BioServiceClient).not_to receive(:eukaryote_result)

    get "/api/eukaryote_variants/#{job.job_id}"
    expect(response).to have_http_status(:ok)
    expect(response.parsed_body).to include("upgrading" => true, "total" => 4)
    get "/api/eukaryote_variants/#{job.job_id}/page"
    expect(response).to have_http_status(:conflict)
    expect(response.parsed_body).to include("upgrading" => true)
    expect(response.parsed_body["error"]).to include("faster format")
    get "/api/eukaryote_variants/#{job.job_id}/map/variants/default"
    expect(response).to have_http_status(:conflict)
    expect(EukaryoteResultUpgradeJob).to have_received(:perform_async).with(job.job_id).once
  end

  it "fails explicitly when published artifacts are missing" do
    path = publish_eukaryote_artifacts(job, @root)
    File.delete(path)
    get "/api/eukaryote_variants/#{job.job_id}"
    expect(response).to have_http_status(:conflict)
    expect(response.parsed_body["error"]).to include("missing")
  end

  it "passes the bioservice's explanations on: 409 for missing tables, 400 for bad requests, 409 when it is down" do
    publish_eukaryote_artifacts(job, @root)
    allow(BioServiceClient).to receive(:eukaryote_result)
      .and_raise(BioServiceClient::Error.new("HTTP 409", status: 409, detail: "Result table is missing: tables/variants/part_000.parquet"))
    get "/api/eukaryote_variants/#{job.job_id}/page"
    expect(response).to have_http_status(:conflict)
    expect(response.parsed_body["error"]).to include("Result table is missing")
    allow(BioServiceClient).to receive(:eukaryote_result)
      .and_raise(BioServiceClient::Error.new("HTTP 400", status: 400, detail: "Page is out of range"))
    get "/api/eukaryote_variants/#{job.job_id}/page", params: { page: 7 }
    expect(response).to have_http_status(:bad_request)
    expect(response.parsed_body["error"]).to eq("Page is out of range")
    allow(BioServiceClient).to receive(:eukaryote_result).and_raise(BioServiceClient::Unavailable.new("refused"))
    get "/api/eukaryote_variants/#{job.job_id}/page"
    expect(response).to have_http_status(:conflict)
    expect(response.parsed_body["error"]).to include("not answering")
  end

  it "serves a bounded genome map region from the bioservice and rejects invalid regions itself" do
    publish_eukaryote_map(job, @root)
    calls = stub_eukaryote_results("region" => { "variants" => [ { "ordinal" => 0 } ], "variants_truncated" => true })
    get "/api/eukaryote_variants/#{job.job_id}/genome_map", params: { contig: "I", start: 2, end: 2 }
    expect(response).to have_http_status(:ok)
    expect(response.parsed_body["variants_truncated"]).to be(true)
    expect(calls.last[:params]).to eq(region_contig: "I", region_start: 2, region_end: 2)
    [ { contig: "other" }, { start: 1 }, { contig: "I", start: 20, end: 10 }, { contig: "I", end: 999999 } ].each do |region|
      get "/api/eukaryote_variants/#{job.job_id}/genome_map", params: region
      expect(response).to have_http_status(:bad_request)
    end
    expect(calls.size).to eq(1)
  end

  it "explains old artifacts without silently showing a different reference" do
    publish_eukaryote_artifacts(job, @root)
    get "/api/eukaryote_variants/#{job.job_id}/genome_map"
    expect(response).to have_http_status(:conflict)
    expect(response.parsed_body["error"]).to include("predates genome maps")
  end

  it "answers the CGView map manifest itself and passes the viewer's parameters on" do
    publish_eukaryote_map(job, @root, count: 4)
    calls = stub_eukaryote_results(
      "map/variants" => { "count" => 4, "truncated" => false, "columns" => { "abs_pos" => [ 1, 2, 3, 4 ] } },
      "map/genes" => { "genes" => [ { "symbol" => "GENE1" } ], "count" => 1 },
      "map/density" => { "bin_size" => 1, "max_density" => 4, "bins" => { "I" => [ 4 ] } })

    get "/api/eukaryote_variants/#{job.job_id}/map/manifest"
    expect(response).to have_http_status(:ok)
    manifest = response.parsed_body
    # Contig order and absolute offsets are what turn (contig, pos) into the one
    # coordinate CGView plots; without them the map draws nothing.
    expect(manifest["contigs"]).to eq([ { "name" => "I", "length" => 300 }, { "name" => "II", "length" => 500 } ])
    expect(manifest["contig_abs_start"]).to eq("I" => 1, "II" => 301)
    expect(manifest["genome_abs_length"]).to eq(800)
    expect(manifest["impacts"]).to eq("order" => %w[HIGH MODERATE LOW MODIFIER],
                                      "counts" => { "HIGH" => 2, "MODERATE" => 0, "LOW" => 0, "MODIFIER" => 2 })
    expect(manifest["genes"]).to eq("total" => 2, "affected" => 1, "unmapped" => 0)
    expect(response.body).not_to include(@root)
    expect(calls).to be_empty

    get "/api/eukaryote_variants/#{job.job_id}/map/variants/default"
    expect(response.parsed_body.dig("columns", "abs_pos")).to eq([ 1, 2, 3, 4 ])
    get "/api/eukaryote_variants/#{job.job_id}/map/variants/range", params: { absStart: 3, absEnd: 800, impacts: "HIGH,LOW" }
    # VariantController sends max=Infinity for an uncapped request; it reads as the cap.
    get "/api/eukaryote_variants/#{job.job_id}/map/variants/default", params: { max: "Infinity" }
    get "/api/eukaryote_variants/#{job.job_id}/map/variants/default", params: { max: 2 }
    expect(calls.map { |call| call[:params] }).to eq([
      { abs_start: nil, abs_end: nil, limit: 50_000, impacts: nil },
      { abs_start: 3, abs_end: 800, limit: 50_000, impacts: %w[HIGH LOW] },
      { abs_start: nil, abs_end: nil, limit: 50_000, impacts: nil },
      { abs_start: nil, abs_end: nil, limit: 2, impacts: nil } ])

    get "/api/eukaryote_variants/#{job.job_id}/map/variants/genes", params: { all: "1" }
    expect(response.parsed_body.fetch("genes").pluck("symbol")).to eq([ "GENE1" ])
    expect(calls.last[:params]).to eq(all_genes: true)
    get "/api/eukaryote_variants/#{job.job_id}/map/variants/density", params: { impacts: "HIGH" }
    expect(response.parsed_body.fetch("max_density")).to eq(4)
    expect(calls.last[:params]).to eq(impacts: [ "HIGH" ])

    get "/api/eukaryote_variants/#{job.job_id}/map/variants/default", params: { impacts: "pathogenic" }
    expect(response).to have_http_status(:bad_request)
  end

  it "keeps the map inside the job's own results and behind the same authorization" do
    publish_eukaryote_map(job, @root)
    paths = %w[map/manifest map/variants/default map/variants/density map/variants/genes]

    # A selection that is not this job's is refused rather than silently answered
    # from the unfiltered result.
    get "/api/eukaryote_variants/#{job.job_id}/map/manifest", params: { selection_id: 999 }
    expect(response).to have_http_status(:conflict)

    job.update!(claim_digest: foreign_claim_digest)
    paths.each do |suffix|
      get "/api/eukaryote_variants/#{job.job_id}/#{suffix}"
      expect(response).to have_http_status(:not_found)
    end
  end

  it "explains a map request against a result that predates genome maps" do
    publish_eukaryote_artifacts(job, @root)
    get "/api/eukaryote_variants/#{job.job_id}/map/manifest"
    expect(response).to have_http_status(:conflict)
    expect(response.parsed_body["error"]).to include("predates genome maps")
    # The results header reads the same gene totals and must not fail with them.
    get "/api/eukaryote_variants/#{job.job_id}"
    expect(response).to have_http_status(:ok)
    expect(response.parsed_body).to include("map" => nil)
  end

  it "reports a malformed map index explicitly" do
    path = publish_eukaryote_map(job, @root)
    File.write(File.join(File.dirname(path), "genome_map.json"), { schema_version: 9 }.to_json)
    get "/api/eukaryote_variants/#{job.job_id}/map/manifest"
    expect(response).to have_http_status(:conflict)
    expect(response.parsed_body["error"]).to include("Unsupported genome map format")
  end
end
