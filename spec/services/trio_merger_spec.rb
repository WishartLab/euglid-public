require "rails_helper"
require "tmpdir"
require "zlib"

# Assembling a trio from separately-called per-sample VCFs.
#
# The reason this class exists is the last describe block: a site present in the
# proband but absent from a parent's file is NOT hom-ref — it was never asserted.
# bcftools fills it with ./., the ingest keeps it as `missing`, and the run is
# flagged joint_called=false so downstream de novo calls degrade honestly. Anything
# that quietly turned those into hom-ref would manufacture de novo variants.
#
# The bcftools merge runs in the bioservice and is tested there
# (bioservice/tests/test_vcf_normalize.py). Here the bioservice is stood in for by
# a merged file of the shape it writes, and what is tested is Rails' half: the
# request, the answer, and the ingest of the no-call fill.
RSpec.describe TrioMerger do
  around { |example| Dir.mktmpdir { |tmp| @tmp = tmp; example.run } }

  def work_dir = File.join(@tmp, "work")

  # Each parent's file as uploaded. Rails reads only its header — the build check —
  # so a header with the contig length a build is known by is all a file needs.
  GRCH38_CHR1 = 248_956_422
  GRCH37_CHR1 = 249_250_621
  CHM13_CHR1  = 248_387_328

  def input(name, chr1_length = GRCH38_CHR1)
    path = File.join(@tmp, "#{name}.vcf")
    contig = chr1_length ? "##contig=<ID=chr1,length=#{chr1_length}>\n" : ""
    File.write(path, "##fileformat=VCFv4.2\n#{contig}" \
                     "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t#{name}\n")
    path
  end

  let(:inputs) do
    [ { path: input("PROBAND1"), role: Sample::PROBAND },
      { path: input("MOTHER1"),  role: Sample::MOTHER },
      { path: input("FATHER1"),  role: Sample::FATHER } ]
  end

  let(:roles) { { "PROBAND1" => "proband", "MOTHER1" => "mother", "FATHER1" => "father" } }

  # What `bcftools merge` makes of three single-sample files: the proband carries
  # 1000 and 2000, the mother only 2000, the father only 3000 — and every site a
  # file never mentioned is ./. for that sample.
  let(:merged_path) { write_merged(%w[PROBAND1 MOTHER1 FATHER1]) }

  def write_merged(columns, path = File.join(work_dir, "merged.vcf.gz"))
    FileUtils.mkdir_p(File.dirname(path))
    Zlib::GzipWriter.open(path) { |gz| gz.write(<<~VCF) }
      ##fileformat=VCFv4.2
      ##FILTER=<ID=PASS,Description="All filters passed">
      ##contig=<ID=chr1,length=248956422>
      ##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
      ##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">
      ##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype Quality">
      #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t#{columns.join("\t")}
      chr1\t1000\t.\tA\tG\t100\tPASS\t.\tGT:DP:GQ\t0/1:40:60\t./.:.:.\t./.:.:.
      chr1\t2000\t.\tA\tG\t100\tPASS\t.\tGT:DP:GQ\t0/1:40:60\t0/1:40:60\t./.:.:.
      chr1\t3000\t.\tA\tG\t100\tPASS\t.\tGT:DP:GQ\t./.:.:.\t./.:.:.\t0/1:40:60
    VCF
    path
  end

  # :none: a representation-only multiallelic split, which is what the class
  # documents as correct for already-normalized inputs.
  def merger(region: nil, reference: :none)
    described_class.new(inputs: inputs, reference: reference, work_dir: work_dir, region: region)
  end

  describe "#merge!" do
    it "asks the bioservice to merge every input under its role" do
      requests = stub_vcf_normalization(output: merged_path, sample_roles: roles)

      result = merger(region: "chr1:1-5000").merge!

      expect(requests.first).to eq(inputs: inputs.map { |input| input.merge(structural_paths: []) },
                                   work_dir: work_dir, reference: nil, check_ref: false,
                                   region: "chr1:1-5000", source_build: "GRCh38")
      expect(result).to include(merged_path: merged_path, sample_roles: roles,
                                status: VcfNormalizer::SPLIT_ONLY)
      expect(result[:receipt]).to include("bcftools" => "1.21", "command" => "bcftools norm -m -any")
      expect(result[:tool_versions].keys).to eq([ "_normalize" ])
    end

    # Each person's copy-number/SV files ride with them, and a GRCh37 trio is
    # lifted: the run's _liftover receipt keeps what the headers said.
    it "sends each person's companion files and a GRCh37 trio's liftover" do
      cnv = input("PROBAND1_CNV", GRCH37_CHR1)
      requests = stub_vcf_normalization(output: merged_path, sample_roles: roles,
                                        receipt_extra: { "liftover" => { "inputs" => {} } })
      mt = input("PROBAND1_MT", GRCH37_CHR1)
      lifted_inputs = [ inputs.first.merge(structural_paths: [ cnv ], mitochondrial_path: mt), *inputs.drop(1) ]
      %w[PROBAND1 MOTHER1 FATHER1].each { |name| input(name, GRCH37_CHR1) }

      result = described_class.new(inputs: lifted_inputs, work_dir: work_dir, source_build: "GRCh37").merge!

      expect(requests.first[:inputs].first).to eq(path: inputs.first[:path], role: "proband",
                                                  structural_paths: [ cnv ], mitochondrial_path: mt)
      expect(requests.first[:source_build]).to eq("GRCh37")
      expect(result[:tool_versions]["_liftover"]["submitted_header"]).to include("detected" => "GRCh37")
    end

    it "checks REF against the bioservice host's reference by default" do
      requests = stub_vcf_normalization(output: merged_path, sample_roles: roles)

      described_class.new(inputs: inputs, work_dir: work_dir).merge!

      expect(requests.first).to include(reference: nil, check_ref: true)
    end

    # The same refusal a single file gets, so a job fails on it without a retry.
    it "passes a refusal through with the bioservice's message" do
      allow(BioServiceClient).to receive(:normalize_vcf).and_return(
        "success" => false, "error" => "GRCh38 reference FASTA not found on the bioservice host: /x/GRCh38.fa"
      )

      expect { merger.merge! }.to raise_error(VcfNormalizer::Refused, /reference FASTA not found/)
    end

    # Checked file by file, before anything is merged: a GRCh37 file merged first
    # would come back as a wall of REF-mismatch errors instead of its build.
    it "refuses a GRCh37 parent's file before asking the bioservice for anything" do
      allow(BioServiceClient).to receive(:normalize_vcf)
      inputs[1][:path] = input("MOTHER1", GRCH37_CHR1)

      expect { merger.merge! }
        .to raise_error(AssemblyGuard::WrongAssembly, /\Amother \(MOTHER1\.vcf\): This file is GRCh37/)
      expect(BioServiceClient).not_to have_received(:normalize_vcf)
    end

    # One GRCh37 file in a trio is rarely alone; finding them one upload at a time
    # would take three.
    it "names every file of another build, not only the first" do
      allow(BioServiceClient).to receive(:normalize_vcf)
      inputs[1][:path] = input("MOTHER1", GRCH37_CHR1)
      inputs[2][:path] = input("FATHER1", CHM13_CHR1)

      expect { merger.merge! }.to raise_error(AssemblyGuard::WrongAssembly) { |error|
        expect(error.message).to include("mother (MOTHER1.vcf): This file is GRCh37")
        expect(error.message).to include("father (FATHER1.vcf): This file is T2T-CHM13")
        expect(error.message).not_to include("proband")
        expect(error.detected).to eq("GRCh37")
      }
    end

    # An unreadable build is not a wrong build, for a trio as for a single file.
    it "lets a file with no build information through" do
      requests = stub_vcf_normalization(output: merged_path, sample_roles: roles)
      inputs[0][:path] = input("PROBAND1", nil)

      merger.merge!

      expect(requests.size).to eq(1)
    end

    it "raises its own error for anything else" do
      allow(BioServiceClient).to receive(:normalize_vcf)
        .and_raise(BioServiceClient::Error.new("HTTP 500: Internal Server Error", status: 500))

      expect { merger.merge! }.to raise_error(TrioMerger::Error, /HTTP 500/)
    end
  end

  describe "#merge_and_ingest!" do
    let(:job) { Job.create!(job_type: :vcf_file, status: :running) }
    let(:run) { merger.merge_and_ingest!(job) }

    before { stub_vcf_normalization(output: merged_path, sample_roles: roles) }

    it "ingests as a NON-joint-called trio with the declared roles" do
      expect(run.joint_called).to be(false)
      expect(run.study_design).to eq(AnalysisRun::TRIO)
      expect(run.samples.pluck(:name, :pedigree_role)).to contain_exactly(
        [ "PROBAND1", "proband" ], [ "MOTHER1", "mother" ], [ "FATHER1", "father" ]
      )
    end

    it "points the job at the merged file, not the originals" do
      run
      expect(job.reload.genome_file_path).to eq(File.join(work_dir, "merged.vcf.gz"))
    end

    # bcftools renames a sample name that repeats across the files (SAMPLE1,
    # 2:SAMPLE1, 3:SAMPLE1), and the bioservice reports the roles by those names.
    it "ingests renamed duplicate sample names under the roles reported for them" do
      columns = %w[SAMPLE1 2:SAMPLE1 3:SAMPLE1]
      stub_vcf_normalization(output: write_merged(columns, File.join(work_dir, "dup", "merged.vcf.gz")),
                             sample_roles: columns.zip(%w[proband mother father]).to_h)

      expect(run.study_design).to eq(AnalysisRun::TRIO)
      expect(run.samples.pluck(:name, :pedigree_role)).to contain_exactly(
        [ "SAMPLE1", "proband" ], [ "2:SAMPLE1", "mother" ], [ "3:SAMPLE1", "father" ]
      )
    end

    # Not inferred from the argument: :configured says which reference to use, and
    # only the bioservice knows that it was there and was checked.
    it "records the normalization the bioservice reports" do
      expect(run.normalization_status).to eq(VcfNormalizer::SPLIT_ONLY)
      expect(run.tool_versions.dig("_normalize", "bcftools")).to eq("1.21")
      checked = merger(reference: :configured).merge_and_ingest!(Job.create!(job_type: :vcf_file, status: :running))
      expect(checked.normalization_status).to eq(VcfNormalizer::FAIL_CLOSED)
    end
  end

  describe "the no-call fill — the reason joint_called is false" do
    let(:job) { Job.create!(job_type: :vcf_file, status: :running) }

    before { stub_vcf_normalization(output: merged_path, sample_roles: roles) }

    def zygosity_at(run, pos, sample)
      run.variant_calls
         .joins(:allele, :sample)
         .find_by(alleles: { pos: pos }, samples: { name: sample })
         &.zygosity
    end

    it "records a parent who never asserted the site as missing, not hom_ref" do
      run = merger.merge_and_ingest!(job)

      # Site 1000 is proband-only. Neither parent's file mentions it.
      expect(zygosity_at(run, 1000, "PROBAND1")).to eq(VariantCall::HET)
      expect(zygosity_at(run, 1000, "MOTHER1")).to eq(VariantCall::MISSING)
      expect(zygosity_at(run, 1000, "FATHER1")).to eq(VariantCall::MISSING)
    end

    it "degrades that site to de_novo_unconfirmed rather than calling de novo" do
      run = merger.merge_and_ingest!(job)
      InheritanceDeriver.new(run).derive!

      label = run.run_variants.joins(:allele).find_by(alleles: { pos: 1000 }).inheritance
      expect(label).to eq(RunVariant::DE_NOVO_UNCONFIRMED)
    end

    it "still calls a genuinely shared site inherited" do
      run = merger.merge_and_ingest!(job)
      InheritanceDeriver.new(run).derive!

      label = run.run_variants.joins(:allele).find_by(alleles: { pos: 2000 }).inheritance
      expect(label).to eq(RunVariant::INHERITED)
    end
  end
end
