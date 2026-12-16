require "rails_helper"
require "tmpdir"
require "tempfile"

# Normalization on the single-file path. The behaviour under test is not "bcftools
# runs" but the three things skipping it cost: unmatched indels, an overstated VAF,
# and a normalization_status that claimed more than it knew.
#
# bcftools itself runs in the bioservice and is tested there
# (bioservice/tests/test_vcf_normalize.py). What is tested here is Rails' half: the
# build check that has to read the submitted file first, the request, and turning
# the answer back into a Result that is never built on missing output.
RSpec.describe VcfNormalizer do
  around { |example| Dir.mktmpdir { |dir| @dir = dir; example.run } }

  def write_source(body)
    path = File.join(@dir, "in.vcf")
    File.write(path, body)
    path
  end

  # What the bioservice answers: normalization.json written in the work dir.
  def answer_with(manifest)
    allow(BioServiceClient).to receive(:normalize_vcf) do |work_dir:, **|
      FileUtils.mkdir_p(work_dir)
      path = File.join(work_dir, "normalization.json")
      File.write(path, JSON.generate(manifest))
      { "success" => true, "manifest_path" => path }
    end
  end

  describe "#normalize!" do
    let(:source) { write_source("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\n") }
    let(:work_dir) { File.join(@dir, "w") }
    let(:normalized) { File.join(work_dir, "normalized.vcf.gz") }
    let(:receipt) do
      { "status" => described_class::FAIL_CLOSED, "bcftools" => "1.21", "reference" => "/ref/GRCh38.fa",
        "command" => "bcftools norm -m -any -c e -f /ref/GRCh38.fa", "degraded" => [], "seconds" => 0.4 }
    end

    before do
      FileUtils.mkdir_p(work_dir)
      File.write(normalized, "bgzf bytes")
    end

    it "asks the bioservice to normalize the source and returns what it reports" do
      answer_with("normalized_path" => normalized, "status" => described_class::FAIL_CLOSED,
                  "receipt" => receipt)

      result = described_class.new(source: source, work_dir: work_dir, reference: "/ref/GRCh38.fa").normalize!

      expect(BioServiceClient).to have_received(:normalize_vcf)
        .with(inputs: [ { path: source, structural_paths: [] } ], work_dir: work_dir,
              reference: "/ref/GRCh38.fa", check_ref: true, region: nil, source_build: "GRCh38")
      expect(result.path).to eq(normalized)
      expect(result.status).to eq(described_class::FAIL_CLOSED)
      expect(result).to be_fail_closed
      expect(result.receipt).to eq(receipt)
    end

    # The fail-closed half. A REF that disagrees with the reference means the file
    # is not describing this genome; the bioservice's message names the position.
    it "fails with the bioservice's own message when it refuses the file" do
      allow(BioServiceClient).to receive(:normalize_vcf).and_return(
        "success" => false,
        "error" => "bcftools failed (exit 255): Reference allele mismatch at chr1:1000100"
      )

      expect { described_class.new(source: source, work_dir: work_dir).normalize! }
        .to raise_error(described_class::Refused, "bcftools failed (exit 255): Reference allele mismatch at chr1:1000100")
    end

    # A run built on a file that is not there would ingest nothing and call it done.
    it "refuses an answer whose normalized file is missing" do
      answer_with("normalized_path" => File.join(work_dir, "gone.vcf.gz"),
                  "status" => described_class::SPLIT_ONLY, "receipt" => receipt)

      expect { described_class.new(source: source, work_dir: work_dir).normalize! }
        .to raise_error(described_class::Error, /missing or empty/)
    end

    it "refuses an answer that names no manifest on disk" do
      allow(BioServiceClient).to receive(:normalize_vcf)
        .and_return("success" => true, "manifest_path" => File.join(work_dir, "nope.json"))

      expect { described_class.new(source: source, work_dir: work_dir).normalize! }
        .to raise_error(described_class::Error, /no manifest/)
    end

    it "reports a bioservice failure as a normalization error" do
      allow(BioServiceClient).to receive(:normalize_vcf)
        .and_raise(BioServiceClient::Error.new("HTTP 500: bcftools is not on the bioservice's PATH", status: 500))

      expect { described_class.new(source: source, work_dir: work_dir).normalize! }
        .to raise_error(described_class::Error, /not on the bioservice's PATH/)
    end

    # Not a problem with the submitted file, so not reported as one — and not a
    # Refused, which a job fails on without retrying.
    it "reports a bioservice failure as an error a retry may clear, not a refusal" do
      allow(BioServiceClient).to receive(:normalize_vcf)
        .and_raise(BioServiceClient::Error.new("HTTP 500: Internal Server Error", status: 500))

      expect { described_class.new(source: source, work_dir: work_dir).normalize! }
        .to raise_error(described_class::Error) { |error| expect(error).not_to be_a(described_class::Refused) }
    end

    it "lets an unreachable bioservice through as itself" do
      allow(BioServiceClient).to receive(:normalize_vcf)
        .and_raise(BioServiceClient::Unavailable.new("Bio service unavailable: connection refused"))

      expect { described_class.new(source: source, work_dir: work_dir).normalize! }
        .to raise_error(BioServiceClient::Unavailable)
    end
  end

  # The bioservice host checks REF against its own GRCh38 unless told otherwise, so
  # Rails never has to know where the pipeline host keeps it.
  describe "which reference the bioservice is asked to use" do
    let(:source) { write_source("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\n") }
    let!(:requests) { stub_vcf_normalization }

    def normalize(reference)
      described_class.new(source: source, work_dir: File.join(@dir, "w"), reference: reference).normalize!
    end

    it "names none by default, so the host checks against its own" do
      result = described_class.new(source: source, work_dir: File.join(@dir, "w")).normalize!

      expect(requests.first).to include(reference: nil, check_ref: true)
      expect(result.status).to eq(described_class::FAIL_CLOSED)
    end

    it "names a FASTA when given one" do
      normalize(Pathname.new("/ref/other.fa"))
      expect(requests.first).to include(reference: "/ref/other.fa", check_ref: true)
    end

    it "skips the REF check only when told to, with :none" do
      result = normalize(:none)

      expect(requests.first).to include(reference: nil, check_ref: false)
      expect(result.status).to eq(described_class::SPLIT_ONLY)
    end

    # A nil used to mean "no reference configured here", which is how a quiet
    # split-only run happened on a host that had simply not set one.
    it "refuses a nil rather than reading it as no reference" do
      expect { normalize(nil) }.to raise_error(ArgumentError, /:configured, :none or a FASTA path/)
      expect(requests).to be_empty
    end
  end

  # multi_allelic and original_key have to survive a split that happened before
  # the ingester saw the file, or a normalized run reports every site as
  # bi-allelic and RunFieldBackfill's multi-allelic exclusion stops working.
  describe "the ingester reading OLD_REC back" do
    def ingest(body)
      path = File.join(@dir, "in.vcf")
      File.write(path, body)
      job = Job.create!(job_type: :vcf_file, status: :running, genome_file_path: path)
      VcfTableIngester.new(job).ingest!
    end

    it "takes multi_allelic and original_key from the pre-split record" do
      run = ingest(<<~VCF)
        ##fileformat=VCFv4.2
        ##contig=<ID=chr1,length=248956422>
        ##INFO=<ID=OLD_REC,Number=1,Type=String,Description="original">
        ##FORMAT=<ID=GT,Number=1,Type=String,Description="gt">
        #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1
        chr1\t1000094\t.\tCCG\tC\t50\tPASS\tOLD_REC=chr1|1000100|GCG|G,GC|1\tGT\t1/0
        chr1\t1000101\t.\tCG\tC\t50\tPASS\tOLD_REC=chr1|1000100|GCG|G,GC|2\tGT\t0/1
      VCF

      expect(run.run_variants.pluck(:multi_allelic)).to all(be true)
      expect(run.run_variants.pluck(:original_key).uniq).to eq([ "chr1:1000100:GCG:G,GC" ])
    end

    it "reports a genuinely bi-allelic normalized row as such" do
      run = ingest(<<~VCF)
        ##fileformat=VCFv4.2
        ##contig=<ID=chr1,length=248956422>
        ##INFO=<ID=OLD_REC,Number=1,Type=String,Description="original">
        #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
        chr1\t1000094\t.\tCCG\tC\t50\tPASS\tOLD_REC=chr1|1000100|GCCG|CCG|1
      VCF

      expect(run.run_variants.first.multi_allelic).to be false
    end

    # OLD_REC is ours, not the submitter's vocabulary. Publishing it would offer
    # info.OLD_REC as a filter field on every normalized run.
    it "does not publish OLD_REC as a filterable field or keep it in extra" do
      run = ingest(<<~VCF)
        ##fileformat=VCFv4.2
        ##contig=<ID=chr1,length=248956422>
        ##INFO=<ID=OLD_REC,Number=1,Type=String,Description="original">
        ##INFO=<ID=platforms,Number=1,Type=Integer,Description="p">
        #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
        chr1\t1000094\t.\tCCG\tC\t50\tPASS\tOLD_REC=chr1|1000100|GCG|G,GC|1;platforms=4
      VCF

      expect(run.available_fields).to include("info.platforms")
      expect(run.available_fields).not_to include("info.OLD_REC")
      expect(run.run_variants.first.extra).not_to have_key("OLD_REC")
      expect(run.run_variants.first.extra["platforms"]).to eq("4")
    end

    # An unnormalized file still has to work: a direct caller, or a host with no
    # reference configured, gets the in-Ruby split and the old behaviour.
    it "falls back to this row's ALT count when there is no OLD_REC" do
      run = ingest(<<~VCF)
        ##fileformat=VCFv4.2
        ##contig=<ID=chr1,length=248956422>
        #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
        chr1\t1000100\t.\tGCG\tG,GC\t50\tPASS\t.
      VCF

      expect(run.run_variants.count).to eq(2)
      expect(run.run_variants.pluck(:multi_allelic)).to all(be true)
      expect(run.run_variants.pluck(:original_key).uniq).to eq([ "chr1:1000100:GCG:G,GC" ])
    end

    it "ignores a malformed OLD_REC rather than asserting from it" do
      run = ingest(<<~VCF)
        ##fileformat=VCFv4.2
        ##contig=<ID=chr1,length=248956422>
        ##INFO=<ID=OLD_REC,Number=1,Type=String,Description="original">
        #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
        chr1\t1000094\t.\tCCG\tC\t50\tPASS\tOLD_REC=garbage
      VCF

      rv = run.run_variants.first
      expect(rv.multi_allelic).to be false
      expect(rv.original_key).to eq("chr1:1000094:CCG:C")
    end
  end

  # The guard has to read what the submitter sent, before bcftools rewrites
  # anything. Getting this backwards was a real mistake during F1: normalizing
  # first hands a GRCh37 file to `-c e`, which fails on REF mismatches — true, but
  # it replaces AssemblyGuard's "this file is GRCh37, here is what to do" with a
  # wall of position errors. Both the web upload and `rake variants:ingest` call
  # this one method so neither can reassemble the sequence wrongly.
  describe ".prepare!" do
    # Every FORMAT tag declared, because bcftools rejects a record using one that
    # is not.
    FORMATS = [
      %(##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">),
      %(##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">),
      %(##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">)
    ].freeze

    def write_vcf(dir, *header_lines)
      path = File.join(dir, "in.vcf")
      File.write(path, (header_lines + FORMATS + [
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1",
        "chr1\t100\t.\tA\tG\t50\tPASS\t.\tGT:DP:GQ\t0/1:20:40"
      ]).join("\n") + "\n")
      path
    end

    before { allow(BioServiceClient).to receive(:normalize_vcf) }

    it "refuses a GRCh37 file before asking the bioservice for anything" do
      source = write_vcf(@dir, "##fileformat=VCFv4.2", "##contig=<ID=chr1,length=249250621>")
      work = File.join(@dir, "norm")

      expect { described_class.prepare!(source: source, work_dir: work) }
        .to raise_error(AssemblyGuard::WrongAssembly, /GRCh37/)
      # Nothing was asked for or written, so a refusal costs no disk and leaves
      # nothing to undo — which is the reason the guard runs first rather than second.
      expect(BioServiceClient).not_to have_received(:normalize_vcf)
      expect(Dir.exist?(work)).to be(false)
    end

    it "refuses a T2T-CHM13 file the same way" do
      source = write_vcf(@dir, "##fileformat=VCFv4.2", "##contig=<ID=chr1,length=248387328>")

      expect { described_class.prepare!(source: source, work_dir: File.join(@dir, "norm")) }
        .to raise_error(AssemblyGuard::WrongAssembly, /T2T-CHM13/)
      expect(BioServiceClient).not_to have_received(:normalize_vcf)
    end

    # The pipeline host may keep GRCh38 somewhere else entirely, so normalization
    # never sends Rails' path.
    it "normalizes a GRCh38 file against the bioservice host's reference, not this one's" do
      source = write_vcf(@dir, "##fileformat=VCFv4.2", "##contig=<ID=chr1,length=248956422>")
      requests = stub_vcf_normalization(output: source)

      Tempfile.create("ref") do |reference|
        stub_const("ENV", ENV.to_h.merge("REFERENCE_FASTA_PATH" => reference.path))
        result = described_class.prepare!(source: source, work_dir: File.join(@dir, "norm"))

        expect(requests.first).to include(reference: nil, check_ref: true, source_build: "GRCh38")
        expect(result.path).to eq(source)
        expect(result.receipt["command"]).to include("bcftools norm")
        expect(result.liftover).to be_nil
        expect(result.tool_versions.keys).to eq([ "_normalize" ])
      end
    end

    # Declaring GRCh37 is the submitter asking for the liftover: the GRCh37 file
    # goes to the bioservice as GRCh37, and the run's _liftover receipt keeps what
    # the submitted header said beside what the liftover measured.
    it "sends a file declared GRCh37 to be lifted, and keeps what its header said" do
      source = write_vcf(@dir, "##fileformat=VCFv4.2", "##contig=<ID=chr1,length=249250621>")
      requests = stub_vcf_normalization(output: source, receipt_extra: {
        "liftover" => { "source_build" => "GRCh37", "inputs" => { "single" => { "records" => 10, "lifted" => 9 } } }
      })

      result = described_class.prepare!(source: source, work_dir: File.join(@dir, "norm"), source_build: "GRCh37")

      expect(requests.first).to include(source_build: "GRCh37")
      expect(result.liftover).to include("source_build" => "GRCh37",
                                         "submitted_header" => { "detected" => "GRCh37",
                                                                 "evidence" => "contig chr1 is 249250621 bases, the GRCh37 length" })
      expect(result.tool_versions.keys).to contain_exactly("_normalize", "_liftover")
    end

    it "refuses a liftover asked of a file whose header proves GRCh38" do
      source = write_vcf(@dir, "##fileformat=VCFv4.2", "##contig=<ID=chr1,length=248956422>")
      stub_vcf_normalization

      expect do
        described_class.prepare!(source: source, work_dir: File.join(@dir, "norm"), source_build: "GRCh37")
      end.to raise_error(AssemblyGuard::WrongAssembly, /submitted as GRCh37 .* but it is GRCh38/)
      expect(BioServiceClient).not_to have_received(:normalize_vcf)
    end

    # Copy-number and SV files go to the bioservice with the main file, and their
    # builds are checked like it: a GRCh37 CNV file beside a GRCh38 VCF is refused.
    it "checks and sends the same person's copy-number and structural files" do
      source = write_vcf(@dir, "##fileformat=VCFv4.2", "##contig=<ID=chr1,length=248956422>")
      cnv = File.join(@dir, "s.cnv.vcf")
      File.write(cnv, "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=248956422>\n#CHROM\tPOS\tID\tREF\tALT\n")
      requests = stub_vcf_normalization(output: source)

      described_class.prepare!(source: source, work_dir: File.join(@dir, "norm"), structural_paths: [ cnv ])
      expect(requests.first[:inputs]).to eq([ { path: source, structural_paths: [ cnv ] } ])

      File.write(cnv, "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=249250621>\n#CHROM\tPOS\tID\tREF\tALT\n")
      expect do
        described_class.prepare!(source: source, work_dir: File.join(@dir, "norm2"), structural_paths: [ cnv ])
      end.to raise_error(AssemblyGuard::WrongAssembly, /GRCh37/)
    end

    # A separate chrM file is sent with the main file, and its build checked like it.
    it "checks and sends a separate chrM file" do
      source = write_vcf(@dir, "##fileformat=VCFv4.2", "##contig=<ID=chr1,length=248956422>")
      mt = File.join(@dir, "s.mt.vcf")
      File.write(mt, "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=248956422>\n#CHROM\tPOS\tID\tREF\tALT\n")
      requests = stub_vcf_normalization(output: source)

      described_class.prepare!(source: source, work_dir: File.join(@dir, "norm"), mitochondrial_path: mt)
      expect(requests.first[:inputs]).to eq([ { path: source, structural_paths: [], mitochondrial_path: mt } ])

      File.write(mt, "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=249250621>\n#CHROM\tPOS\tID\tREF\tALT\n")
      expect do
        described_class.prepare!(source: source, work_dir: File.join(@dir, "norm2"), mitochondrial_path: mt)
      end.to raise_error(AssemblyGuard::WrongAssembly, /GRCh37/)
    end
  end
end
