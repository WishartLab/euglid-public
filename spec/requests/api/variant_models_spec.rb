require "rails_helper"
require "tmpdir"

# The structure card's "Model this variant": what is queued, what is refused
# and why, how a build is reported, and who may read the model files.
RSpec.describe "Variant models", type: :request do
  around do |example|
    Dir.mktmpdir do |dir|
      @root = dir
      example.run
    end
  end

  let(:job) do
    Job.create!(job_type: :vcf_file, status: :completed, claim_digest: claim_as!).tap do |j|
      upload = File.join(@root, "uploads", j.job_id)
      FileUtils.mkdir_p(upload)
      j.update!(genome_file_path: File.join(upload, "input.vcf.gz"))
    end
  end
  let(:run) do
    AnalysisRun.create!(job: job, assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
                        annotation_provider: AnalysisRun::PROVIDER_NATIVE, study_design: AnalysisRun::TRIO)
  end
  let(:allele) do
    a = Allele.create!(assembly_accession: run.assembly_accession, chromosome_accession: "NC_000020.11",
      chrom_label: "chr20", pos: 1000, end_pos: 1000, ref: "T", alt: "C", variant_class: Allele::SNV,
      allele_hash: Allele.canonical_hash(assembly_accession: run.assembly_accession,
                                         chromosome_accession: "NC_000020.11", pos: 1000, ref: "T", alt: "C"))
    RunVariant.create!(analysis_run: run, allele: a, first_pass_ordinal: 1, first_pass_template: FilterTemplates::DEFAULT)
    a
  end

  let(:predicted) do
    { "tier" => "predicted", "source" => "afdb", "id" => "AF-Q07973-F1", "file" => "afdb/AF-Q07973-F1-v6/model.cif",
      "sha256" => "a" * 64, "residue" => { "chain" => "A", "auth_seq_id" => "303", "ins_code" => "",
                                           "label_seq_id" => 303, "plddt" => 90.0, "interpretable" => true } }
  end
  let(:experimental) do
    { "tier" => "experimental", "source" => "pdb", "id" => "2NQ3", "file" => "pdb/2nq3/entry.cif",
      "sha256" => "b" * 64, "residue" => { "chain" => "A", "auth_seq_id" => "82", "ins_code" => "", "label_seq_id" => 100 } }
  end

  def structure_answer(structures: [ predicted ], ref: "Cys", alt: "Ser", status: "resolved", reason: nil)
    { status: status, reason: reason, variant: { position: 303, ref: ref, alt: alt, consequence: "missense_variant" },
      "structures" => structures }
  end

  def path(suffix = "") = "/api/analysis_runs/#{run.id}/variants/#{allele.id}/structure/model#{suffix}"
  def body = JSON.parse(response.body)
  def dir = File.join(@root, "uploads", job.job_id, "structures", "allele_#{allele.id}")

  def finish_model!
    FileUtils.mkdir_p(File.join(dir, "model"))
    File.write(File.join(dir, "model", "wt.cif"), "data_WT\n")
    File.write(File.join(dir, "model", "mt.cif"), "data_MT\n")
    File.write(File.join(dir, "model", "manifest.json"), JSON.generate(
      fingerprint: "fp", protocol: "wt-template-gbn2-v1", mutation: { ref: "CYS", alt: "SER", residue: "303" },
      metrics: { rmsd_local_heavy: 0.08, relative_sasa: { wt: 0.01, mt: 0.01 } }, versions: { openmm: "8.6.1" },
      seconds: { total: 50 }, created_at: "2026-11-23T00:00:00+00:00"
    ))
  end

  describe "POST" do
    it "queues a model on the AlphaFold structure and writes down what was asked" do
      allow(VariantStructure).to receive(:for).and_return(structure_answer)
      expect(VariantModelJob).to receive(:perform_async).with(run.id, allele.id)

      post path

      expect(response).to have_http_status(:accepted)
      expect(body["status"]).to eq("building")
      asked = JSON.parse(File.read(File.join(dir, "request.json")))
      expect(asked).to include("ref" => "CYS", "alt" => "SER")
      expect(asked["template"]).to include("file" => "afdb/AF-Q07973-F1-v6/model.cif", "chain" => "A", "residue" => "303")
      expect(asked["fingerprint"]).to match(/\A\h{64}\z/)
      expect(File).to exist(File.join(dir, "building"))
    end

    it "prefers the experimental chain when one placed the residue" do
      allow(VariantStructure).to receive(:for).and_return(structure_answer(structures: [ experimental, predicted ]))
      allow(VariantModelJob).to receive(:perform_async)

      post path

      expect(JSON.parse(File.read(File.join(dir, "request.json")))["template"])
        .to include("id" => "2NQ3", "file" => "pdb/2nq3/entry.cif", "residue" => "82")
    end

    it "does not queue a second build while one is under way" do
      allow(VariantStructure).to receive(:for).and_return(structure_answer)
      expect(VariantModelJob).to receive(:perform_async).once

      post path
      post path

      expect(response).to have_http_status(:accepted)
    end

    it "answers ready, without queueing, when the same model is already built" do
      allow(VariantStructure).to receive(:for).and_return(structure_answer)
      allow(VariantModelJob).to receive(:perform_async)
      post path
      FileUtils.rm_f(File.join(dir, "building"))
      finish_model!

      expect(VariantModelJob).not_to receive(:perform_async)
      post path

      expect(response).to have_http_status(:ok)
      expect(body["status"]).to eq("ready")
    end

    it "refuses a change that is not a substitution" do
      allow(VariantStructure).to receive(:for).and_return(structure_answer(ref: "Cys", alt: "Cys"))
      expect(VariantModelJob).not_to receive(:perform_async)

      post path

      expect(response).to have_http_status(:unprocessable_content)
      expect(body["message"]).to include("missense")
    end

    it "refuses an AlphaFold residue too uncertain to model in" do
      uncertain = predicted.deep_merge("residue" => { "plddt" => 33.75, "interpretable" => false })
      allow(VariantStructure).to receive(:for).and_return(structure_answer(structures: [ uncertain ]))

      post path

      expect(response).to have_http_status(:unprocessable_content)
      expect(body["message"]).to include("below 70", "pLDDT 34")
    end

    it "passes on why there is no structure" do
      allow(VariantStructure).to receive(:for)
        .and_return(structure_answer(status: "other_transcript", reason: "numbered on another transcript", structures: []))

      post path

      expect(response).to have_http_status(:unprocessable_content)
      expect(body["message"]).to eq("numbered on another transcript")
    end

    it "is a 503 when the structures cannot be looked up" do
      allow(VariantStructure).to receive(:for).and_raise(BioServiceClient::Unavailable, "refused")

      post path

      expect(response).to have_http_status(:service_unavailable)
    end
  end

  describe "GET" do
    it "reports a variant nobody asked to model" do
      get path
      expect(body).to eq("status" => "none")
    end

    it "reports a finished model with its metrics and the run's own file URLs" do
      finish_model!

      get path

      expect(body["status"]).to eq("ready")
      expect(body["model"]["metrics"]).to include("rmsd_local_heavy" => 0.08)
      expect(body["files"]).to eq(
        "wt" => "/api/analysis_runs/#{run.id}/variants/#{allele.id}/structure/model/wt.cif",
        "mt" => "/api/analysis_runs/#{run.id}/variants/#{allele.id}/structure/model/mt.cif"
      )
    end

    it "reports why the last attempt failed" do
      FileUtils.mkdir_p(dir)
      File.write(File.join(dir, "error.json"), JSON.generate(message: "This variant cannot be modelled: chain B is not in the template."))

      get path

      expect(body).to eq("status" => "failed", "message" => "This variant cannot be modelled: chain B is not in the template.")
    end

    it "treats a building marker older than an hour as abandoned" do
      FileUtils.mkdir_p(dir)
      File.write(File.join(dir, "building"), "")
      File.utime(2.hours.ago.to_time, 2.hours.ago.to_time, File.join(dir, "building"))

      get path

      expect(body["status"]).to eq("none")
    end

    it "is a 404 for an allele that is not the run's" do
      get "/api/analysis_runs/#{run.id}/variants/#{allele.id + 999}/structure/model"
      expect(response).to have_http_status(:not_found)
    end

    it "is a 404 for a run that is not the reader's" do
      stranger = AnalysisRun.create!(job: Job.create!(job_type: :vcf_file, status: :completed),
                                     assembly_accession: run.assembly_accession,
                                     annotation_provider: AnalysisRun::PROVIDER_NATIVE, study_design: AnalysisRun::TRIO)
      get "/api/analysis_runs/#{stranger.id}/variants/#{allele.id}/structure/model"
      expect(response).to have_http_status(:not_found)
    end
  end

  describe "GET the model files" do
    it "sends a finished model's file to the run's reader, never cached publicly" do
      finish_model!

      get path("/mt.cif")

      expect(response).to have_http_status(:ok)
      expect(response.body).to eq("data_MT\n")
      expect(response.headers["Cache-Control"]).to include("private")
    end

    it "is a 404 before the model exists" do
      get path("/wt.cif")
      expect(response).to have_http_status(:not_found)
    end

    it "serves only the two model files" do
      finish_model!
      get path("/manifest.json")
      expect(response).to have_http_status(:not_found)
    end
  end
end
