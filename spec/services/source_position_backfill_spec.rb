require "rails_helper"
require "tmpdir"
require "zlib"

# A run lifted from GRCh37 before the liftover kept SRC_CHROM/SRC_POS has no
# GRCh37 positions, so the read view cannot open its reads. The backfill lifts
# the job's own file again (VcfNormalizer, stubbed here: the bioservice's own
# tests cover the liftover) and copies the positions onto the matching rows.
RSpec.describe SourcePositionBackfill do
  let(:uploads) { Pathname.new(Dir.mktmpdir("uploads")) }
  let(:tags) { %w[SRC_CHROM SRC_POS] }
  let(:lifted_before) { { "_liftover" => { "source_build" => "GRCh37", "inputs" => { "single" => { "lifted" => 3 } } } } }

  before { allow(JobArtifacts).to receive(:uploads_root).and_return(uploads) }
  after { FileUtils.rm_rf(uploads) }

  def lifted_run(tool_versions: lifted_before, genome_filename: "family.vcf.gz")
    job = Job.create!(job_type: :vcf_file, status: :completed, genome_filename: genome_filename)
    dir = uploads.join(job.job_id)
    FileUtils.mkdir_p(dir.join("norm"))
    File.write(dir.join("variants.vcf.gz"), "the submitted GRCh37 file")
    job.update!(genome_file_path: dir.join("norm", "normalized.vcf.gz").to_s)
    AnalysisRun.create!(job: job, assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
                        annotation_provider: AnalysisRun::PROVIDER_NATIVE, study_design: AnalysisRun::SINGLETON,
                        tool_versions: tool_versions)
  end

  def plant(run, accession:, label:, pos:, ref:, alt:, end_pos: nil, surfaced: true, extra: {})
    hash = Allele.canonical_hash(assembly_accession: run.assembly_accession, chromosome_accession: accession,
                                 pos: pos, ref: ref, alt: alt, end_pos: end_pos)
    allele = Allele.create!(assembly_accession: run.assembly_accession, chromosome_accession: accession,
                            chrom_label: label, pos: pos, end_pos: end_pos || pos, ref: ref, alt: alt,
                            allele_hash: hash, variant_class: alt.start_with?("<") ? Allele::DEL : Allele::SNV)
    RunVariant.create!(analysis_run: run, allele: allele, first_pass_ordinal: surfaced ? 1 : nil, extra: extra)
  end

  # What the bioservice writes: the normalized GRCh38 records with the GRCh37
  # position BCFtools/liftover --write-src keeps on each.
  def normalizes_to(records, kept: tags)
    allow(VcfNormalizer).to receive(:prepare!) do |source:, work_dir:, **|
      expect(File.basename(source)).to eq("variants.vcf.gz")
      path = File.join(work_dir, "normalized.vcf.gz")
      Zlib::GzipWriter.open(path) do |gz|
        gz.puts "##fileformat=VCFv4.2"
        gz.puts %w[#CHROM POS ID REF ALT QUAL FILTER INFO FORMAT P].join("\t")
        records.each { |record| gz.puts record }
      end
      VcfNormalizer::Result.new(path: path, status: VcfNormalizer::FAIL_CLOSED, receipt: { "bcftools" => "1.22" },
                                liftover: { "source_build" => "GRCh37",
                                            "inputs" => { "single" => { "source_position_tags" => kept } } })
    end
  end

  let(:records) do
    [
      "chr1\t1000100\t.\tA\tG\t50\tPASS\tDP=30;SRC_CHROM=1;SRC_POS=1000000\tGT\t0/1",
      "chr1\t2000100\t.\tA\tG\t50\tPASS\tSRC_CHROM=1;SRC_POS=2000000\tGT\t0/1",
      "chr2\t5000\t.\tN\t<DEL>\t50\tPASS\tSVTYPE=DEL;END=9000;SRC_CHROM=2;SRC_POS=4800\tGT\t0/1"
    ]
  end

  describe "a run lifted before the positions were kept" do
    let(:run) { lifted_run }
    let!(:snv) { plant(run, accession: "NC_000001.11", label: "chr1", pos: 1_000_100, ref: "A", alt: "G", extra: { "DP" => "30" }) }
    let!(:quiet) { plant(run, accession: "NC_000001.11", label: "chr1", pos: 2_000_100, ref: "A", alt: "G", surfaced: false) }
    let!(:deletion) { plant(run, accession: "NC_000002.12", label: "chr2", pos: 5000, ref: "N", alt: "<DEL>", end_pos: 9000) }
    let!(:unlifted) { plant(run, accession: "NC_000003.12", label: "chr3", pos: 700, ref: "C", alt: "T") }

    before { normalizes_to(records) }

    it "copies the GRCh37 position onto the surfaced rows, keyed as the ingest keys them" do
      result = described_class.new(run).run!

      expect(result).to have_attributes(scope: "candidates", rows_in_scope: 3, rows_filled: 2,
                                        records_with_position: 3, skipped: nil)
      expect(snv.reload.extra).to eq("DP" => "30", "SRC_CHROM" => "1", "SRC_POS" => "1000000")
      expect(deletion.reload.extra).to include("SRC_CHROM" => "2", "SRC_POS" => "4800")
      expect(quiet.reload.extra).not_to have_key("SRC_POS")
      expect(unlifted.reload.extra).not_to have_key("SRC_POS")
    end

    it "lets the variants API give the read view its position" do
      described_class.new(run).run!

      expect(VariantRows.source_position("GRCh37", snv.reload))
        .to eq(build: "GRCh37", chrom: "1", pos: 1_000_000)
    end

    it "fills every row with SCOPE all" do
      result = described_class.new(run, scope: "all").run!

      expect(result).to have_attributes(rows_in_scope: 4, rows_filled: 3)
      expect(quiet.reload.extra).to include("SRC_POS" => "2000000")
    end

    it "records a receipt, removes its working copy and is not repeated" do
      described_class.new(run).run!

      receipt = run.reload.tool_versions["_source_positions"]
      expect(receipt).to include("status" => "complete", "scope" => "candidates", "rows_filled" => 2,
                                 "rows_in_scope" => 3, "source" => "variants.vcf.gz")
      expect(uploads.join(run.job.job_id, "source-positions")).not_to exist
      expect(described_class.new(run).run!.skipped).to eq("already filled (candidates)")
      expect(described_class.new(run, scope: "all").run!.skipped).to be_nil
    end

    it "keeps the working copy when asked" do
      described_class.new(run, keep: true).run!

      expect(uploads.join(run.job.job_id, "source-positions", "normalized.vcf.gz")).to exist
    end

    it "refuses when the pipeline host's liftover keeps no positions" do
      normalizes_to(records.map { |r| r.sub(/;?SRC_CHROM=\w+;SRC_POS=\d+/, "") }, kept: [])

      expect { described_class.new(run).run! }.to raise_error(described_class::Error, /did not keep GRCh37 positions/)
      expect(snv.reload.extra).not_to have_key("SRC_POS")
      expect(uploads.join(run.job.job_id, "source-positions")).not_to exist
    end
  end

  it "finds a scripted job's file by its own name" do
    run = lifted_run(genome_filename: "FAM01 FAM01.hc.vcf.gz")
    dir = uploads.join(run.job.job_id)
    FileUtils.mv(dir.join("variants.vcf.gz"), dir.join("FAM01.hc.vcf.gz"))
    allow(VcfNormalizer).to receive(:prepare!) { |source:, **| raise "normalized #{File.basename(source)}" }

    expect { described_class.new(run).run! }.to raise_error(RuntimeError, "normalized FAM01.hc.vcf.gz")
  end

  it "keys a real file's records as VcfTableIngester did" do
    fixture = Rails.root.join("spec/fixtures/variants/hg002_slice.vcf").to_s
    job = Job.create!(job_type: :vcf_file, status: :running, genome_file_path: fixture)
    run = VcfTableIngester.new(job).ingest!
    run.update!(tool_versions: run.tool_versions.to_h.merge(lifted_before))
    FileUtils.mkdir_p(uploads.join(job.job_id))
    File.write(uploads.join(job.job_id, "variants.vcf.gz"), "the submitted GRCh37 file")
    lifted = File.readlines(fixture).reject { |l| l.start_with?("#") }.map do |line|
      cols = line.chomp.split("\t")
      cols[7] = [ cols[7] == "." ? nil : cols[7], "SRC_CHROM=1", "SRC_POS=#{cols[1].to_i - 10}" ].compact.join(";")
      cols.join("\t")
    end
    normalizes_to(lifted)

    result = described_class.new(run, scope: "all").run!

    expect(result.rows_in_scope).to eq(20)
    expect(result.rows_filled).to eq(20)
  end

  it "skips a run whose liftover kept the positions at ingest" do
    run = lifted_run(tool_versions: { "_liftover" => { "source_build" => "GRCh37",
                                                       "inputs" => { "single" => { "source_position_tags" => tags } } } })

    expect(described_class.new(run).run!.skipped).to eq("kept at ingest")
  end

  it "refuses a run that was never lifted" do
    run = lifted_run(tool_versions: {})

    expect { described_class.new(run).run! }.to raise_error(described_class::Error, /not lifted from GRCh37/)
  end

  it "refuses when the submitted file is gone" do
    run = lifted_run
    FileUtils.rm(uploads.join(run.job.job_id, "variants.vcf.gz"))

    expect { described_class.new(run).run! }.to raise_error(described_class::Error, /give SOURCE=<path>/)
  end

  it "refuses an unknown scope" do
    expect { described_class.new(lifted_run, scope: "some") }.to raise_error(described_class::Error, /SCOPE/)
  end
end
