require "rails_helper"
require "tmpdir"

# The canonical variant path end to end: ingest -> inheritance -> filter cascade,
# driven by the job rather than by rake.
#
# The load-bearing behaviour here is the failure split. The ingest commits millions
# of rows and is the expensive artifact; inheritance and the cascade are cheap,
# idempotent, re-runnable derivations over it. So an ingest failure fails the job,
# but an analysis failure must NOT — failing it would invite a resubmit that
# re-ingests everything to recover a step that takes seconds.
RSpec.describe VariantIngestJob do
  let(:fixture) { Rails.root.join("spec/fixtures/variants/hg002_slice.vcf").to_s }

  # #preflight! asks the annotation service what catalogs it has before starting an
  # hour of ingest. Left unstubbed these examples open a real socket to
  # localhost:8001 and fail with ECONNREFUSED wherever the service is not running —
  # which is every CI runner, and any laptop that has not started it. The
  # orchestration under test here is the ingest/analysis failure split, not the
  # service, so the boundary is stubbed and asserted on separately below.
  let(:health) do
    { "sources" => [ { "name" => "gnomad_exomes", "available" => true, "detail" => "all 24 contigs" } ],
      "usable" => [ "gnomad_exomes" ] }
  end

  before do
    allow(PythonAnnotationClient).to receive(:health).and_return(health)
    allow(RemoteRunAnnotator).to receive(:new).and_return(
      instance_double(RemoteRunAnnotator, annotate!: { "status" => "complete", "sources" => {} })
    )
    # Normalization runs bcftools in the bioservice, stubbed for the same reason.
    # The fixture holds no multi-allelic or unaligned record, so its normalized
    # copy is itself.
    stub_vcf_normalization
  end

  def vcf_job(path = fixture)
    Job.create!(job_type: :vcf_file, status: :queued, genome_file_path: path)
  end

  describe "the happy path" do
    it "ingests, derives inheritance, runs the cascade, and completes the job" do
      job = vcf_job
      described_class.new.perform(job.job_id)
      job.reload

      expect(job.status).to eq("completed")
      expect(job.progress).to eq(100)
      expect(job.current_step).to eq("Complete")
      expect(job.error_message).to be_nil

      run = AnalysisRun.find_by(job_id: job.id)
      expect(run.records_loaded).to eq(20)
      expect(run.analysis_passes.count).to eq(FilterTemplates::RareDiseaseCascade.passes.size)
    end

    it "asks the predictors only about rare alleles, as every candidate pass does" do
      described_class.new.perform(vcf_job.job_id)

      expect(RemoteRunAnnotator).to have_received(:new)
        .with(an_instance_of(AnalysisRun), hash_including(predictors: "rare"))
    end

    it "does nothing for a job cancelled before it started" do
      job = vcf_job
      job.update!(status: :cancelled)

      described_class.new.perform(job.job_id)

      expect(job.reload.status).to eq("cancelled")
      expect(AnalysisRun.where(job_id: job.id)).to be_empty
    end

    # The Han trio (29 October): cancelled from its page, it annotated on, and the
    # same would have flipped it back to completed at the end.
    it "stops at the next stage when cancelled mid-run, and stays cancelled" do
      job = vcf_job
      allow(RemoteRunAnnotator).to receive(:new).and_return(
        instance_double(RemoteRunAnnotator).tap do |annotator|
          allow(annotator).to receive(:annotate!) do
            job.update!(status: :cancelled, current_step: "Cancelled by user")
            { "status" => "complete", "sources" => {} }
          end
        end
      )

      described_class.new.perform(job.job_id)

      expect(job.reload.status).to eq("cancelled")
      expect(job.current_step).to eq("Cancelled by user")
      expect(AnalysisRun.find_by(job_id: job.id).analysis_passes).to be_empty
    end

    it "hands the annotator a stop that reads the job's own status" do
      job = vcf_job
      described_class.new.perform(job.job_id)

      expect(RemoteRunAnnotator).to have_received(:new) do |_run, options|
        expect(options[:stop].call).to be(false)
        job.update!(status: :cancelled)
        expect(options[:stop].call).to be(true)
      end
    end

    it "reports the annotation passes as not evaluated on a bare VCF" do
      # The shipped cascade filters on TCAG/ANNOVAR columns. A plain VCF carries
      # none of them, so every pass must come back unevaluable with the fields it
      # lacked — not as zero candidates. This is exactly what Phase 2 removes.
      job = vcf_job
      described_class.new.perform(job.job_id)

      passes = AnalysisRun.find_by(job_id: job.id).analysis_passes
      expect(passes.map(&:variant_count)).to all(be_nil)
      expect(passes.first.unavailable_fields).to include("field:gnomad_exome_all")
    end
  end

  describe "when the post-ingest analysis fails" do
    before do
      runner = instance_double(PassRunner)
      allow(PassRunner).to receive(:new).and_return(runner)
      allow(runner).to receive(:run!).and_raise(StandardError, "cascade exploded")
    end

    it "keeps the job completed — the ingested rows are not discarded" do
      job = vcf_job
      described_class.new.perform(job.job_id)
      job.reload

      expect(job.status).to eq("completed")
      expect(AnalysisRun.find_by(job_id: job.id).records_loaded).to eq(20)
    end

    it "records what failed and how to re-run it, rather than failing silently" do
      job = vcf_job
      described_class.new.perform(job.job_id)
      job.reload

      expect(job.current_step).to eq("Ingest complete; analysis incomplete")
      expect(job.error_message).to include("cascade exploded")
      expect(job.error_message).to include("rake variants:run_passes")
    end
  end

  # A configuration problem on our side: not retried, and the submitter reads that
  # much, while which catalogs were missing, and why, stays for us.
  it "tells the submitter annotation is unavailable and keeps the source detail for admins" do
    allow(PythonAnnotationClient).to receive(:health).and_return(
      "usable" => [],
      "sources" => [ { "name" => "gnomad_exomes", "available" => false, "detail" => "VARIANT_CATALOG_ROOT is not set" } ]
    )
    job = vcf_job

    expect { described_class.new.perform(job.job_id) }.not_to raise_error
    job.reload

    expect(job.status).to eq("failed")
    expect(job.error_message).to eq("Variant annotation is unavailable on our side right now, so this " \
                                    "submission could not be annotated or filtered.")
    expect(job.error_detail).to include("gnomad_exomes: VARIANT_CATALOG_ROOT is not set")
  end

  # A refusal is about the file, or a host without its GRCh38 reference: a retry
  # sends the same request and is refused the same way, so the job fails at once
  # and Sidekiq is not asked to try again. An outage is different, and is retried.
  describe "when normalization does not happen" do
    it "fails the job without a retry when the bioservice refuses the file" do
      allow(BioServiceClient).to receive(:normalize_vcf).and_return(
        "success" => false,
        "error" => "bcftools failed (exit 255): Reference allele mismatch at chr1:1000100"
      )
      job = vcf_job

      expect { described_class.new.perform(job.job_id) }.not_to raise_error
      job.reload

      expect(job.status).to eq("failed")
      expect(job.current_step).to eq("Normalization refused")
      expect(job.error_message).to include("Reference allele mismatch at chr1:1000100")
      expect(AnalysisRun.find_by(job_id: job.id)).to be_nil
    end

    it "re-raises when the bioservice cannot be reached, so Sidekiq retries" do
      allow(BioServiceClient).to receive(:normalize_vcf)
        .and_raise(BioServiceClient::Unavailable.new("Bio service unavailable: connection refused"))
      job = vcf_job

      expect { described_class.new.perform(job.job_id) }.to raise_error(BioServiceClient::Unavailable)
      job.reload
      expect(job.status).to eq("running")
      expect(job.error_detail).to include("connection refused")
    end
  end

  # Normalized by the bioservice, and recorded as such: without the status the run
  # defaulted to "input_trusted", and its results page warned that the files were
  # never split or left-aligned.
  describe "a trio submitted through the website" do
    around { |example| Dir.mktmpdir { |tmp| @tmp = tmp; example.run } }

    it "records how the bioservice normalized it" do
      roles = { "PROBAND1" => "proband", "MOTHER1" => "mother", "FATHER1" => "father" }
      files = roles.map do |name, role|
        path = File.join(@tmp, "#{role}.vcf")
        File.write(path, "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=248956422>\n" \
                         "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t#{name}\n")
        { "role" => role, "path" => path }
      end
      merged = File.join(@tmp, "merged.vcf")
      File.write(merged, <<~VCF)
        ##fileformat=VCFv4.2
        ##contig=<ID=chr1,length=248956422>
        ##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
        #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tPROBAND1\tMOTHER1\tFATHER1
        chr1\t1000\t.\tA\tG\t100\tPASS\t.\tGT\t0/1\t./.\t./.
      VCF
      stub_vcf_normalization(output: merged, sample_roles: roles)
      job = Job.create!(job_type: :vcf_file, status: :queued, joint_called: false, source_files: files)

      described_class.new.perform(job.job_id)

      run = AnalysisRun.find_by(job_id: job.id)
      expect(run.normalization_status).to eq(VcfNormalizer::FAIL_CLOSED)
      expect(run.tool_versions.dig("_normalize", "bcftools")).to eq("1.21")
    end
  end

  # A male carries one X outside the pseudoautosomal regions. DRAGEN writes his
  # calls there as haploid; GATK and DeepVariant write `1/1`, which read as
  # hom-alt left the X-linked label (hemizygous proband) unreachable.
  describe "sex, affected status and companion files" do
    around { |example| Dir.mktmpdir { |tmp| @tmp = tmp; example.run } }

    def chrx_vcf(sample = "S1")
      path = File.join(@tmp, "chrx.vcf")
      File.write(path, <<~VCF)
        ##fileformat=VCFv4.2
        ##contig=<ID=chrX,length=156040895>
        ##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
        ##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">
        #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t#{sample}
        chrX\t100000\t.\tA\tG\t50\tPASS\t.\tGT:DP\t1/1:30
        chrX\t5000000\t.\tA\tG\t50\tPASS\t.\tGT:DP\t1/1:30
      VCF
      path
    end

    def zygosity_at(run, pos)
      VariantCall.joins(:allele).find_by(analysis_run_id: run.id, alleles: { pos: pos }).zygosity
    end

    it "reads a declared male's 1/1 outside the PARs as hemizygous, and records why" do
      job = Job.create!(job_type: :vcf_file, status: :queued, genome_file_path: chrx_vcf,
                        pedigree: { "S1" => { "sex" => "male" } })

      described_class.new.perform(job.job_id)

      run = AnalysisRun.find_by(job_id: job.id)
      expect(run.samples.first.sex).to eq("male")
      expect(zygosity_at(run, 100_000)).to eq(VariantCall::HOM_ALT)     # PAR1: two copies
      expect(zygosity_at(run, 5_000_000)).to eq(VariantCall::HEMI)
      expect(run.tool_versions.dig("_ingest", "counts", "hemizygous_from_diploid")).to eq(1)
      expect(run.tool_versions.dig("_sex", "samples", "S1")).to include("used" => "male", "source" => "declared")
    end

    it "takes an undeclared sex from the chrX check, and says it was inferred" do
      stub_vcf_normalization(receipt_extra: { "sex_check" => {
        "method" => "bcftools stats", "samples" => { "S1" => { "call" => "male", "het_fraction" => 0.03 } }
      } })
      job = Job.create!(job_type: :vcf_file, status: :queued, genome_file_path: chrx_vcf)

      described_class.new.perform(job.job_id)

      run = AnalysisRun.find_by(job_id: job.id)
      expect(zygosity_at(run, 5_000_000)).to eq(VariantCall::HEMI)
      expect(run.tool_versions.dig("_sex", "samples", "S1")).to include("used" => "male", "source" => "inferred")
    end

    it "keeps a declared sex the chrX check contradicts, and records the disagreement" do
      stub_vcf_normalization(receipt_extra: { "sex_check" => {
        "samples" => { "S1" => { "call" => "male", "het_fraction" => 0.03 } }
      } })
      job = Job.create!(job_type: :vcf_file, status: :queued, genome_file_path: chrx_vcf,
                        pedigree: { "S1" => { "sex" => "female", "affected" => true } })

      described_class.new.perform(job.job_id)

      run = AnalysisRun.find_by(job_id: job.id)
      sample = run.samples.first
      expect([ sample.sex, sample.affected ]).to eq([ "female", true ])
      expect(zygosity_at(run, 5_000_000)).to eq(VariantCall::HOM_ALT)
      expect(run.tool_versions.dig("_sex", "samples", "S1")).to include("used" => "female", "conflict" => true)
    end

    it "sends a single file's companion files to normalization" do
      cnv = File.join(@tmp, "s.cnv.vcf")
      File.write(cnv, "##fileformat=VCFv4.2\n##contig=<ID=chrX,length=156040895>\n#CHROM\tPOS\tID\tREF\tALT\n")
      requests = stub_vcf_normalization
      source = chrx_vcf
      job = Job.create!(job_type: :vcf_file, status: :queued, genome_file_path: source,
                        structural_files: [ { "path" => cnv, "filename" => "s.cnv.vcf" } ])

      described_class.new.perform(job.job_id)

      expect(requests.first[:inputs]).to eq([ { path: source, structural_paths: [ cnv ] } ])
    end

    it "sends a single file's separate chrM file with it, and fails when it has gone" do
      mt = File.join(@tmp, "s.mt.vcf")
      File.write(mt, "##fileformat=VCFv4.2\n##contig=<ID=chrM,length=16569>\n#CHROM\tPOS\tID\tREF\tALT\n")
      requests = stub_vcf_normalization
      source = chrx_vcf
      job = Job.create!(job_type: :vcf_file, status: :queued, genome_file_path: source,
                        mitochondrial_file: { "path" => mt, "filename" => "s.mt.vcf" })

      described_class.new.perform(job.job_id)

      expect(requests.first[:inputs]).to eq([ { path: source, structural_paths: [], mitochondrial_path: mt } ])

      gone = Job.create!(job_type: :vcf_file, status: :queued, genome_file_path: chrx_vcf,
                         mitochondrial_file: { "path" => File.join(@tmp, "gone.mt.vcf"), "filename" => "gone.mt.vcf" })
      expect { described_class.new.perform(gone.job_id) }
        .to raise_error(VariantTableIngester::Error, /chrM input missing/)
    end

    it "gives a trio's people the sex their role and the form state, and their affected status" do
      roles = { "P" => "proband", "M" => "mother", "F" => "father" }
      files = roles.map do |name, role|
        path = File.join(@tmp, "#{role}.vcf")
        File.write(path, "##fileformat=VCFv4.2\n##contig=<ID=chrX,length=156040895>\n" \
                         "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t#{name}\n")
        { "role" => role, "path" => path, "structural" => [],
          **(role == "proband" ? { "sex" => "male", "affected" => true } : { "affected" => false }) }
      end
      merged = File.join(@tmp, "merged.vcf")
      File.write(merged, <<~VCF)
        ##fileformat=VCFv4.2
        ##contig=<ID=chrX,length=156040895>
        ##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
        #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tP\tM\tF
        chrX\t5000000\t.\tA\tG\t100\tPASS\t.\tGT\t1/1\t0/1\t0/0
      VCF
      stub_vcf_normalization(output: merged, sample_roles: roles)
      job = Job.create!(job_type: :vcf_file, status: :queued, joint_called: false, source_files: files)

      described_class.new.perform(job.job_id)

      run = AnalysisRun.find_by(job_id: job.id)
      people = run.samples.order(:ordinal).map { |s| [ s.pedigree_role, s.sex, s.affected ] }
      expect(people).to eq([ [ "proband", "male", true ], [ "mother", "female", false ], [ "father", "male", false ] ])
      expect(run.run_variants.first.inheritance).to eq(RunVariant::X_LINKED)
    end
  end

  # A trio's three files are checked one by one before anything is merged, and a
  # wrong build fails the job the way a single file's does: at once, naming the
  # file, and without a retry.
  describe "a trio with a file of another build" do
    around { |example| Dir.mktmpdir { |tmp| @tmp = tmp; example.run } }

    def trio_file(role, chr1_length)
      path = File.join(@tmp, "#{role}.vcf")
      File.write(path, "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=#{chr1_length}>\n" \
                       "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t#{role.upcase}\n")
      { "role" => role, "path" => path }
    end

    it "fails the job before merging, naming the file" do
      job = Job.create!(job_type: :vcf_file, status: :queued, joint_called: false, source_files: [
        trio_file("proband", 248_956_422), trio_file("mother", 249_250_621), trio_file("father", 248_956_422)
      ])

      expect { described_class.new.perform(job.job_id) }.not_to raise_error
      job.reload

      expect(job.status).to eq("failed")
      expect(job.current_step).to eq("Wrong genome build")
      expect(job.error_message).to start_with("mother (mother.vcf): This file is GRCh37")
      expect(BioServiceClient).not_to have_received(:normalize_vcf)
    end
  end

  describe "when the ingest itself fails" do
    around { |example| Dir.mktmpdir { |tmp| @tmp = tmp; example.run } }

    it "fails the job with a readable message for an unrecognized table" do
      path = File.join(@tmp, "mystery.tsv")
      File.write(path, "colA\tcolB\tcolC\n1\t2\t3\n")
      job = Job.create!(job_type: :annotated_table, status: :queued, genome_file_path: path)

      described_class.new.perform(job.job_id)
      job.reload

      expect(job.status).to eq("failed")
      expect(job.error_message).to match(/Unrecognized variant file format/)
    end

    # Not failed yet: a retry may still succeed, so the person keeps seeing the
    # step it was on, and SubmissionFailure fails it once no attempt is left.
    it "re-raises anything else for Sidekiq to retry, leaving the job running on its step" do
      path = File.join(@tmp, "missing.vcf")
      job = Job.create!(job_type: :vcf_file, status: :queued, genome_file_path: path)

      expect { described_class.new.perform(job.job_id) }.to raise_error(StandardError)
      job.reload
      expect(job.status).to eq("running")
      expect(job.current_step).to eq("Ingesting variants")
      expect(job.error_message).to be_nil
      expect(job.error_detail).to start_with("Errno::ENOENT")
    end
  end

  it "does not raise when the job id is unknown" do
    expect { described_class.new.perform("job_does_not_exist") }.not_to raise_error
  end

  it "logs each skipped stage with its own reason rather than calling them all unconfigured" do
    outcome = LocalRunAnnotation::Outcome
    outcomes = [
      outcome.new(stage: "clinvar", status: "complete", receipt: {}, reason: nil),
      outcome.new(stage: "exomiser", status: "skipped", receipt: nil, reason: "the run records no HPO terms"),
      outcome.new(stage: "relatedness", status: "skipped", receipt: nil, reason: "run 5 has 1 sample(s) and no roles")
    ]
    allow(LocalRunAnnotation).to receive(:new).and_return(instance_double(LocalRunAnnotation, run!: outcomes))
    job = Job.new(job_id: "job_skiplog0000")
    worker = described_class.new
    allow(worker.logger).to receive(:info)

    expect(worker.send(:annotate_local!, job, instance_double(AnalysisRun))).to be_nil
    expect(worker.logger).to have_received(:info).with(
      "Variant ingest job_skiplog0000: 2 stage(s) skipped, each with its reason — " \
      "exomiser (the run records no HPO terms); relatedness (run 5 has 1 sample(s) and no roles)")
  end
end
