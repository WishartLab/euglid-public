require "rails_helper"

# Every supported variant upload has exactly one canonical job path.
RSpec.describe "Variant upload routing", type: :request do
  def fixture = Rails.root.join("spec/fixtures/variants/hg002_slice.vcf")

  # Bytes as the name says: gzip for .gz, a ZIP of the one VCF for .zip, plain
  # text otherwise (an annotated table, or a VCF the server must refuse).
  def upload(name)
    if name.end_with?(".zip")
      zip_upload({ name.delete_suffix(".zip").delete_suffix(".vcf") + ".vcf" => File.binread(fixture) }, original_filename: name)
    elsif name.end_with?(".gz")
      gzip_upload(fixture, original_filename: name)
    else
      Rack::Test::UploadedFile.new(fixture, "text/plain", original_filename: name)
    end
  end

  def post_variant(name, params = {})
    post "/api/jobs/file", params: { selected_file: upload(name), data_use_confirmed: true }.merge(params)
  end

  after do
    Job.find_each { |j| FileUtils.rm_rf(Rails.root.join("data", "uploads", j.job_id)) }
  end

  %w[sample.vcf.gz sample.zip].each do |name|
    it "sends #{name} to VariantIngestJob" do
      expect(VariantIngestJob).to receive(:perform_async)
      expect(VcfUploadJob).not_to receive(:perform_async)
      post_variant(name, pipeline: "legacy-is-ignored")
      expect(response).to have_http_status(:created)
      expect(Job.last.job_type).to eq("vcf_file")
    end
  end

  # Annotated tables carry no VCF, so Exomiser, runs of homozygosity and the VCF
  # export could not run on them; they are refused before a job exists.
  %w[annotated.tsv annotated.tsv.gz annotated.txt].each do |name|
    it "refuses the annotated table #{name}" do
      expect(VariantIngestJob).not_to receive(:perform_async)

      expect { post_variant(name) }.not_to change(Job, :count)

      expect(response).to have_http_status(:unprocessable_content)
      expect(response.parsed_body["error"]).to include("Annotated variant tables (.tsv, .txt) are not accepted")
    end
  end

  # A genome can identify a person whatever the file is called, so the submitter
  # says it is de-identified and theirs to upload; the server does not take the
  # form's word for having asked.
  describe "the statement that the file is de-identified and may be uploaded" do
    it "is required of a single VCF and of a trio, before anything is stored" do
      trio = { proband_file: upload("p.vcf.gz"), mother_file: upload("m.vcf.gz"), father_file: upload("f.vcf.gz") }

      [ { selected_file: upload("a.vcf.gz") }, { selected_file: upload("a.vcf.gz"), data_use_confirmed: "false" },
        { selected_file: upload("a.vcf.gz"), data_use_confirmed: "" }, trio ].each do |params|
        expect { post "/api/jobs/file", params: params }.not_to change(Job, :count)
        expect(response).to have_http_status(:unprocessable_content)
        expect(response.parsed_body["error"]).to include("de-identified", "data_use_confirmed=true")
      end
    end

    it "is not asked of a genome" do
      allow(FileAnnotationJob).to receive(:perform_async)
      genome = gzip_upload(Rails.root.join("spec/fixtures/tiny_genome.fasta"), original_filename: "genome.fasta.gz")

      post "/api/jobs/file", params: { genome_file: genome }

      expect(response).to have_http_status(:created)
    end
  end

  describe "the upload limit" do
    # The fixture is a few kilobytes, so a limit just under it exercises the check
    # without writing a large file.
    let(:fixture_bytes) { upload("sized.vcf.gz").size }

    def limit_to(bytes)
      allow(ENV).to receive(:fetch).and_call_original
      allow(ENV).to receive(:fetch).with("MAX_VCF_UPLOAD_BYTES", anything).and_return(bytes.to_s)
    end

    def post_trio(names = %w[proband.vcf.gz mother.vcf.gz father.vcf.gz])
      post "/api/jobs/file", params: {
        proband_file: upload(names[0]), mother_file: upload(names[1]), father_file: upload(names[2]),
        data_use_confirmed: true
      }
    end

    it "refuses a single VCF over the limit before creating a job" do
      limit_to(fixture_bytes - 1)
      expect(VariantIngestJob).not_to receive(:perform_async)

      expect { post_variant("big.vcf.gz") }.not_to change(Job, :count)

      expect(response).to have_http_status(:content_too_large)
      expect(response.parsed_body["error"]).to include("over the upload limit", "(#{fixture_bytes - 1} bytes)")
    end

    it "measures a three-file trio on its total, which is what the proxy limits" do
      limit_to(fixture_bytes * 3 - 1)
      expect(VariantIngestJob).not_to receive(:perform_async)

      expect { post_trio }.not_to change(Job, :count)

      expect(response).to have_http_status(:content_too_large)
      expect(response.parsed_body["error"]).to start_with("These 3 files total")
    end

    it "accepts a trio whose total fits" do
      limit_to(fixture_bytes * 3)
      expect(VariantIngestJob).to receive(:perform_async)

      post_trio

      expect(response).to have_http_status(:created)
      expect(Job.last.source_files.map { |f| f["role"] }).to eq(%w[proband mother father])
    end

    it "refuses an annotated table in a trio slot, which has no genotypes to merge" do
      expect(VariantIngestJob).not_to receive(:perform_async)

      expect { post_trio(%w[proband.vcf.gz mother.tsv father.vcf.gz]) }.not_to change(Job, :count)

      expect(response).to have_http_status(:bad_request)
      expect(response.parsed_body["error"]).to include("Invalid trio file(s): mother.tsv")
    end
  end

  describe "compressed VCFs only" do
    before { allow(VariantIngestJob).to receive(:perform_async) }

    it "refuses a plain .vcf by its name, and a .vcf.gz of plain text by its bytes, before any job exists" do
      expect { post_variant("plain.vcf") }.not_to change(Job, :count)
      expect(response).to have_http_status(:bad_request)
      expect(response.parsed_body["error"]).to include("VCFs are accepted compressed only")

      disguised = Rack::Test::UploadedFile.new(fixture, "text/plain", original_filename: "named.vcf.gz")
      expect { post "/api/jobs/file", params: { selected_file: disguised, data_use_confirmed: true } }.not_to change(Job, :count)
      expect(response).to have_http_status(:unprocessable_content)
      expect(response.parsed_body["error"]).to eq(
        "named.vcf.gz is not compressed. VCFs are accepted compressed only: " \
        "bgzip or gzip it (.vcf.gz), or put it in a .zip, and upload it again."
      )
    end

    it "checks every trio file's bytes, and that a plain companion is a VCF" do
      disguised = Rack::Test::UploadedFile.new(fixture, "text/plain", original_filename: "mother.vcf.gz")
      expect do
        post "/api/jobs/file", params: { proband_file: upload("proband.vcf.gz"), mother_file: disguised,
                                         father_file: upload("father.vcf.gz"), data_use_confirmed: true }
      end.not_to change(Job, :count)
      expect(response.parsed_body["error"]).to start_with("mother.vcf.gz is not compressed.")

      # A companion may be plain text, but only a VCF's.
      bed = Rack::Test::UploadedFile.new(StringIO.new("chr1\t10\t20\n"), "text/plain", original_filename: "s.cnv.vcf")
      expect { post_variant("s.vcf.gz", structural_files: [ bed ]) }.not_to change(Job, :count)
      expect(response).to have_http_status(:unprocessable_content)
      expect(response.parsed_body["error"]).to start_with("s.cnv.vcf is not a VCF")

      expect do
        post "/api/jobs/file", params: { proband_file: upload("proband.vcf.gz"), mother_file: upload("mother.vcf.gz"),
                                         father_file: upload("father.vcf.gz"), father_mitochondrial_file: bed,
                                         data_use_confirmed: true }
      end.not_to change(Job, :count)
      expect(response.parsed_body["error"]).to start_with("s.cnv.vcf is not a VCF")
    end

    it "takes the one VCF out of a ZIP, ignoring an index and macOS metadata beside it" do
      zip = zip_upload({ "calls/sample.vcf" => File.binread(fixture), "calls/sample.vcf.tbi" => "index",
                         "__MACOSX/calls/._sample.vcf" => "metadata" }, original_filename: "calls.zip")
      post "/api/jobs/file", params: { selected_file: zip, data_use_confirmed: true }

      expect(response).to have_http_status(:created)
      path = Job.last.genome_file_path
      expect(File.basename(path)).to eq("variants.vcf")
      expect(File.binread(path)).to eq(File.binread(fixture))
    end

    it "keeps a .vcf.gz inside a ZIP compressed" do
      zip = zip_upload({ "sample.vcf.gz" => ActiveSupport::Gzip.compress(File.binread(fixture)) }, original_filename: "calls.zip")
      post "/api/jobs/file", params: { selected_file: zip, data_use_confirmed: true }

      expect(response).to have_http_status(:created)
      path = Job.last.genome_file_path
      expect(File.basename(path)).to eq("variants.vcf.gz")
      expect(ActiveSupport::Gzip.decompress(File.binread(path))).to eq(File.binread(fixture))
    end

    it "refuses a ZIP with two VCFs or none, and one that is not gzip inside, leaving no job" do
      two = zip_upload({ "a.vcf" => "x", "b.vcf.gz" => "y" }, original_filename: "two.zip")
      expect { post "/api/jobs/file", params: { selected_file: two, data_use_confirmed: true } }.not_to change(Job, :count)
      expect(response).to have_http_status(:unprocessable_content)
      expect(response.parsed_body["error"]).to eq("two.zip holds more than one VCF (a.vcf, b.vcf.gz). Put one VCF in each archive.")

      none = zip_upload({ "readme.txt" => "x" }, original_filename: "none.zip")
      expect { post "/api/jobs/file", params: { selected_file: none, data_use_confirmed: true } }.not_to change(Job, :count)
      expect(response.parsed_body["error"]).to eq("No VCF (.vcf or .vcf.gz) was found inside none.zip.")

      fake = zip_upload({ "sample.vcf.gz" => File.binread(fixture) }, original_filename: "fake.zip")
      expect { post "/api/jobs/file", params: { selected_file: fake, data_use_confirmed: true } }.not_to change(Job, :count)
      expect(response.parsed_body["error"]).to eq("sample.vcf.gz inside fake.zip is named .gz but is not gzip-compressed.")
    end

    it "refuses a ZIP whose VCF expands past the ceiling" do
      allow(VcfUploadPolicy).to receive(:max_uncompressed_bytes).and_return(16)

      expect { post_variant("calls.zip") }.not_to change(Job, :count)
      expect(response).to have_http_status(:unprocessable_content)
      expect(response.parsed_body["error"]).to include("The VCF in calls.zip expands beyond the")
    end
  end

  # What a human VCF submission says beyond its main file.
  describe "the build, copy-number files and the family" do
    before { allow(VariantIngestJob).to receive(:perform_async) }

    def trio_params(extra = {})
      { proband_file: upload("proband.vcf.gz"), mother_file: upload("mother.vcf.gz"), father_file: upload("father.vcf.gz"),
        data_use_confirmed: true }.merge(extra)
    end

    it "records a GRCh37 declaration, which is the liftover being asked for" do
      post_variant("hg19.vcf.gz", source_build: "grch37")

      expect(response).to have_http_status(:created)
      expect(Job.last.source_build).to eq("GRCh37")
    end

    it "leaves GRCh38 as no declaration, and refuses a build it does not know" do
      post_variant("a.vcf.gz", source_build: "GRCh38")
      expect(Job.last.source_build).to be_nil

      expect { post_variant("a.vcf.gz", source_build: "T2T-CHM13") }.not_to change(Job, :count)
      expect(response.parsed_body["error"]).to include("Unknown source_build")
    end

    it "saves a single file's copy-number and SV files beside it" do
      post_variant("s.vcf.gz", structural_files: [ upload("s.cnv.vcf.gz"), upload("s.sv.zip") ])

      files = Job.last.structural_files
      expect(files.map { |f| f["filename"] }).to eq([ "s.cnv.vcf.gz", "s.sv.zip" ])
      # The .zip's plain VCF is extracted; the .vcf.gz stays compressed.
      expect(files.map { |f| File.basename(f["path"]) }).to eq([ "structural0.vcf.gz", "structural1.vcf" ])
      expect(files).to all(satisfy { |f| File.exist?(f["path"]) })
    end

    it "refuses a copy-number file that is not a VCF" do
      expect { post_variant("s.vcf.gz", structural_files: [ upload("s.bed") ]) }.not_to change(Job, :count)
      expect(response.parsed_body["error"]).to include("must be VCFs (.vcf, .vcf.gz")
    end

    # ERDS and similar callers write uncompressed VCFs, so companions may be
    # plain; they are kept as .vcf, as a plain VCF from a ZIP always was.
    it "takes plain copy-number and chrM files, and saves the chrM file on the job" do
      post_variant("s.vcf.gz", structural_files: [ upload("s.cnv.vcf") ], mitochondrial_file: upload("s.mt.vcf"))

      expect(response).to have_http_status(:created)
      job = Job.last
      expect(File.basename(job.structural_files.first["path"])).to eq("structural0.vcf")
      expect(job.mitochondrial_file["filename"]).to eq("s.mt.vcf")
      expect(File.basename(job.mitochondrial_file["path"])).to eq("mitochondrial.vcf")
      expect(File.read(job.mitochondrial_file["path"])).to start_with("##fileformat=VCF")
    end

    it "keeps a compressed chrM file compressed, and refuses one that is not a VCF" do
      post_variant("s.vcf.gz", mitochondrial_file: upload("s.mt.vcf.gz"))
      expect(File.basename(Job.last.mitochondrial_file["path"])).to eq("mitochondrial.vcf.gz")

      expect { post_variant("s.vcf.gz", mitochondrial_file: upload("s.mt.bed")) }.not_to change(Job, :count)
      expect(response.parsed_body["error"]).to include("The chrM file must be a VCF")
    end

    it "leaves the chrM file empty when none is sent" do
      post_variant("s.vcf.gz")
      expect(Job.last.mitochondrial_file).to be_nil
    end

    it "counts copy-number files against the upload limit" do
      bytes = upload("sized.vcf.gz").size
      allow(ENV).to receive(:fetch).and_call_original
      allow(ENV).to receive(:fetch).with("MAX_VCF_UPLOAD_BYTES", anything).and_return((bytes * 2 - 1).to_s)

      expect { post_variant("s.vcf.gz", structural_files: [ upload("s.cnv.vcf.gz") ]) }.not_to change(Job, :count)
      expect(response).to have_http_status(:content_too_large)
    end

    it "keeps each sample's sex and affected status, and a PED file's family under them" do
      ped = Rack::Test::UploadedFile.new(StringIO.new("FAM HG002 HG003 HG004 1 2\nFAM HG003 0 0 1 1\nFAM HG004 0 0 2 1\n"),
                                         "text/plain", original_filename: "family.ped")
      post_variant("trio.vcf.gz", pedigree_file: ped,
                               sample_sex: { "HG004" => "female", "HG005" => "male" }.to_json,
                               sample_affected: { "HG003" => "affected" }.to_json)

      expect(response).to have_http_status(:created)
      pedigree = Job.last.pedigree
      expect(pedigree["HG002"]).to eq("pedigree_role" => "proband", "family_id" => "FAM", "sex" => "male", "affected" => true)
      expect(pedigree["HG003"]).to include("pedigree_role" => "father", "affected" => true)
      expect(pedigree["HG005"]).to eq("sex" => "male")
    end

    it "refuses a sex or a PED it cannot read" do
      expect { post_variant("a.vcf.gz", sample_sex: { "S" => "x" }.to_json) }.not_to change(Job, :count)
      expect(response.parsed_body["error"]).to include("must be male, female or unknown")

      bad = Rack::Test::UploadedFile.new(StringIO.new("FAM A B\n"), "text/plain", original_filename: "bad.ped")
      expect { post_variant("a.vcf.gz", pedigree_file: bad) }.not_to change(Job, :count)
      expect(response.parsed_body["error"]).to include("The pedigree file was refused")
    end

    it "gives a trio's people their sex and affected status, and each their copy-number files" do
      post "/api/jobs/file", params: trio_params(proband_sex: "male", proband_affected: "affected",
                                                 mother_affected: "unaffected",
                                                 proband_structural_files: [ upload("p.cnv.vcf.gz") ],
                                                 proband_mitochondrial_file: upload("p.mt.vcf"),
                                                 source_build: "GRCh37")

      expect(response).to have_http_status(:created)
      job = Job.last
      by_role = job.source_files.to_h { |f| [ f["role"], f ] }
      expect(by_role["proband"]).to include("sex" => "male", "affected" => true)
      expect(by_role["proband"]["structural"].map { |f| f["filename"] }).to eq([ "p.cnv.vcf.gz" ])
      expect(by_role["proband"]["mitochondrial"]["filename"]).to eq("p.mt.vcf")
      expect(File.basename(by_role["proband"]["mitochondrial"]["path"])).to eq("proband_mitochondrial.vcf")
      expect(by_role["mother"]).to include("sex" => "female", "affected" => false, "structural" => [])
      expect(by_role["mother"]).not_to have_key("mitochondrial")
      expect(by_role["father"]).to include("sex" => "male")
      expect(by_role["father"]).not_to have_key("affected")
      expect(job.source_build).to eq("GRCh37")
    end

    it "refuses a parent declared the other sex" do
      expect { post "/api/jobs/file", params: trio_params(mother_sex: "male") }.not_to change(Job, :count)
      expect(response.parsed_body["error"]).to include("mother_sex is male, but a mother is female")
    end

    # The form sent both for a trio, and the trio path read neither, so a trio's
    # HPO terms never reached its run.
    it "keeps a trio's phenotype and named cascade" do
      ReferenceTerm.create!(ontology: "HP", term_id: "HP:0001250", name: "Seizure", payload: {})

      post "/api/jobs/file", params: trio_params(phenotype_terms: "HP:0001250", filter_template: "newgs_snv")

      expect(response).to have_http_status(:created)
      expect(Job.last.phenotype_terms).to eq([ "HP:0001250" ])
      expect(Job.last.filter_template).to eq("newgs_snv")
    end
  end
end
