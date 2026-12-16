require "rails_helper"
require "tmpdir"

# The stage that asks slivar whether the reads support each de novo call and
# relabels the calls that fail.
RSpec.describe DenovoGateRunAnnotator do
  around do |example|
    Dir.mktmpdir do |root|
      @root = root
      example.run
    end
  end

  let(:job) { Job.create!(job_type: :vcf_file, status: :running) }
  let(:run) do
    AnalysisRun.create!(job: job, assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
                        annotation_provider: AnalysisRun::PROVIDER_NATIVE, study_design: AnalysisRun::TRIO)
  end
  let(:table) { File.join(@root, "uploads", job.job_id, "denovo_gate", "denovo_gate.tsv") }

  before do
    normalized = File.join(@root, "uploads", job.job_id, "norm", "normalized.vcf.gz")
    FileUtils.mkdir_p(File.dirname(normalized))
    File.write(normalized, "")
    File.write("#{normalized}.tbi", "")
    job.update!(genome_file_path: normalized)
  end

  def trio!
    run.samples.create!(name: "KID", ordinal: 0, pedigree_role: Sample::PROBAND, sex: "male")
    run.samples.create!(name: "MOM", ordinal: 1, pedigree_role: Sample::MOTHER, sex: "female")
    run.samples.create!(name: "DAD", ordinal: 2, pedigree_role: Sample::FATHER)
  end

  def variant!(chrom, pos, ref, alt, inheritance, variant_class: Allele::SNV, accession: "NC_000001.11")
    allele = Allele.create!(assembly_accession: run.assembly_accession, chromosome_accession: accession,
                            chrom_label: chrom, pos: pos, end_pos: pos + ref.length - 1, ref: ref, alt: alt,
                            allele_hash: Digest::SHA256.hexdigest("#{chrom}:#{pos}:#{ref}:#{alt}"),
                            variant_class: variant_class)
    RunVariant.create!(analysis_run: run, allele: allele, inheritance: inheritance)
  end

  # slivar's table, as tools/denovo_gate.py writes it; contigs as the VCF names them.
  def answer_with(*passing)
    FileUtils.mkdir_p(File.dirname(table))
    File.write(table, "#chrom\tpos\tref\talt\tdenovo\tx_denovo\n" +
                      passing.map { |row| "#{row.join("\t")}\tKID\t.\n" }.join)
    { "success" => true, "passing_path" => table, "candidates" => 9, "passed" => passing.size,
      "reference_block_calls" => 2, "version" => "0.3.1", "seconds" => 1.4,
      "functions" => { "file" => "slivar v0.3.1 js/slivar-functions.js", "sha256" => "6aa6" },
      "config" => { "min_GQ" => 20 }, "expressions" => { "denovo" => "denovo(kid, mom, dad)" } }
  end

  it "keeps a de novo the reads support, lowers one they do not, and restores one that now passes" do
    trio!
    clean = variant!("chr1", 100, "A", "G", RunVariant::DE_NOVO)
    artifact = variant!("chr1", 200, "C", "T", RunVariant::DE_NOVO)
    recovered = variant!("chr1", 300, "G", "GA", RunVariant::DE_NOVO_LOW_SUPPORT, variant_class: Allele::INS)
    inherited = variant!("chr1", 400, "T", "C", RunVariant::MATERNAL)
    cnv = variant!("chr1", 500, "N", "<DEL>", RunVariant::DE_NOVO, variant_class: Allele::CNV)
    long = variant!("chr1", 600, "A" * 60, "A", RunVariant::DE_NOVO, variant_class: Allele::DEL)

    expect(BioServiceClient).to receive(:denovo_gate) do |**request|
      expect(request[:samples]).to eq([ { name: "KID", role: "proband", sex: "male" },
                                        { name: "MOM", role: "mother", sex: "female" },
                                        { name: "DAD", role: "father", sex: nil } ])
      expect(request[:work_dir]).to end_with("uploads/#{job.job_id}/denovo_gate")
      expect(request[:vcf_path]).to end_with("norm/normalized.vcf.gz")
      # The VCF says "1", the alleles "chr1": matched by canonical label.
      answer_with([ "1", 100, "A", "G" ], [ "chr1", 300, "G", "GA" ], [ "chr1", 400, "T", "C" ])
    end

    receipt = described_class.new(run).annotate!

    expect([ clean, artifact, recovered, inherited, cnv, long ].map { |row| row.reload.inheritance })
      .to eq([ RunVariant::DE_NOVO, RunVariant::DE_NOVO_LOW_SUPPORT, RunVariant::DE_NOVO,
               RunVariant::MATERNAL, RunVariant::DE_NOVO, RunVariant::DE_NOVO ])
    expect(receipt).to include("status" => "complete", "tool" => "slivar 0.3.1", "alleles_processed" => 3,
                               "alleles_matched" => 2, "kept" => 2, "lowered" => 1, "restored" => 1,
                               "not_tested" => 2, "reference_block_calls" => 2, "tool_seconds" => 1.4)
  end

  it "leaves a structural caller's de novo calls, classed DEL or INS, as they are" do
    trio!
    deletion = variant!("chr1", 700, "N", "<DEL>", RunVariant::DE_NOVO, variant_class: Allele::DEL)
    insertion = variant!("chr1", 800, "A", "<INS>", RunVariant::DE_NOVO, variant_class: Allele::INS)
    allow(BioServiceClient).to receive(:denovo_gate).and_return(answer_with)

    receipt = described_class.new(run).annotate!

    expect([ deletion, insertion ].map { |row| row.reload.inheritance }).to all(eq(RunVariant::DE_NOVO))
    expect(receipt).to include("lowered" => 0, "alleles_processed" => 0, "not_tested" => 2)
  end

  it "is the same answer the second time" do
    trio!
    artifact = variant!("chr1", 200, "C", "T", RunVariant::DE_NOVO)
    allow(BioServiceClient).to receive(:denovo_gate).and_return(answer_with)

    described_class.new(run).annotate!
    receipt = described_class.new(run).annotate!

    expect(artifact.reload.inheritance).to eq(RunVariant::DE_NOVO_LOW_SUPPORT)
    expect(receipt).to include("kept" => 0, "lowered" => 0, "restored" => 0, "alleles_processed" => 1)
  end

  it "is a skip with a reason without both parents, on a host without slivar, or with no bioservice" do
    run.samples.create!(name: "KID", ordinal: 0, pedigree_role: Sample::PROBAND)
    run.samples.create!(name: "MOM", ordinal: 1, pedigree_role: Sample::MOTHER)
    expect { described_class.new(run).annotate! }.to raise_error(RunAnnotator::PreflightError, /both parents/)

    run.samples.destroy_all
    trio!
    allow(BioServiceClient).to receive(:denovo_gate).and_return("success" => true, "skipped" => "slivar is not installed on this host")
    expect { described_class.new(run).annotate! }.to raise_error(RunAnnotator::PreflightError, /not installed/)

    allow(BioServiceClient).to receive(:denovo_gate).and_return("success" => false, "error" => "no such VCF: x")
    expect { described_class.new(run).annotate! }.to raise_error(RunAnnotator::PreflightError, /no such VCF/)

    allow(BioServiceClient).to receive(:denovo_gate).and_raise(BioServiceClient::Unavailable.new("refused"))
    expect { described_class.new(run).annotate! }.to raise_error(RunAnnotator::PreflightError, /could not be reached/)
  end

  it "changes no label when the table is missing" do
    trio!
    artifact = variant!("chr1", 200, "C", "T", RunVariant::DE_NOVO)
    allow(BioServiceClient).to receive(:denovo_gate).and_return(answer_with.merge("passing_path" => File.join(@root, "none.tsv")))

    expect { described_class.new(run).annotate! }.to raise_error(RunAnnotator::PreflightError, /not on this host/)
    expect(artifact.reload.inheritance).to eq(RunVariant::DE_NOVO)
  end

  it "runs after the family check and before the ACMG suggester" do
    stages = LocalRunAnnotation::STAGES.keys
    expect(stages.index("denovo_gate")).to be > stages.index("relatedness")
    expect(stages.index("denovo_gate")).to be < stages.index("acmg")
  end
end
