require "rails_helper"
require "tmpdir"

# The canonical path's genome-build guard. Cases mirror
# bioservice/tests/test_assembly_guard.py one for one: the two implementations
# are deliberately identical, and a divergence between them is the bug this
# suite exists to catch.
RSpec.describe AssemblyGuard do
  def header(*lines) = lines.map { |l| "#{l}\n" }

  describe ".detect" do
    it "reads GRCh38 from contig lengths" do
      detection = described_class.detect(header(
        "##fileformat=VCFv4.2",
        "##contig=<ID=chr1,length=248956422>",
        "##contig=<ID=chr2,length=242193529>"
      ))

      expect(detection.build).to eq("GRCh38")
      expect(detection.evidence).to include("chr1", "248956422")
    end

    # 1000 Genomes style: the contig is named "1", not "chr1". The length is the
    # signal, so the naming convention must not decide whether the guard looks.
    it "reads GRCh37 from a contig length on an unprefixed id" do
      detection = described_class.detect(header("##contig=<ID=1,length=249250621>"))

      expect(detection.build).to eq("GRCh37")
    end

    # The one that catches a file whose autosomes were never declared. hg19's
    # chrM is the rCRS plus two bases.
    it "reads GRCh37 from the chrM length alone" do
      expect(described_class.detect(header("##contig=<ID=chrM,length=16571>")).build)
        .to eq("GRCh37")
    end

    it "reads GRCh38 from the chrM length alone" do
      expect(described_class.detect(header("##contig=<ID=chrM,length=16569>")).build)
        .to eq("GRCh38")
    end

    it "reads the build from a ##reference string" do
      expect(described_class.detect(header("##reference=file:///refs/hg19.fa")).build)
        .to eq("GRCh37")
      expect(described_class.detect(header("##reference=GRCh38_full_analysis_set.fna")).build)
        .to eq("GRCh38")
    end

    it "reads the build from a contig assembly= attribute" do
      expect(described_class.detect(header("##contig=<ID=chr1,length=111,assembly=GRCh37>")).build)
        .to eq("GRCh37")
    end

    # Absence of evidence is not evidence of a wrong build. A site-only header is
    # a normal thing to receive and must pass.
    it "reports nil when the header carries no signal" do
      detection = described_class.detect(header("##fileformat=VCFv4.2"))

      expect(detection.build).to be_nil
      expect(detection).to be_unknown
    end

    it "ignores scaffolds, which carry no per-build signal" do
      expect(described_class.detect(header("##contig=<ID=GL000207.1,length=4262>")).build)
        .to be_nil
    end

    # A GRCh37 signal ends the scan wherever it appears. Averaging a contradictory
    # header would be the one outcome worse than refusing it.
    it "refuses a header carrying both signals, in either order" do
      grch38_first = header(
        "##contig=<ID=chr1,length=248956422>",
        "##contig=<ID=chr2,length=243199373>"
      )
      grch37_first = header(
        "##contig=<ID=chr2,length=243199373>",
        "##contig=<ID=chr1,length=248956422>"
      )

      expect(described_class.detect(grch38_first).build).to eq("GRCh37")
      expect(described_class.detect(grch37_first).build).to eq("GRCh37")
    end

    it "names what proved the build, not just the build" do
      detection = described_class.detect(header("##contig=<ID=chr17,length=81195210>"))

      expect(detection.evidence).to eq("contig chr17 is 81195210 bases, the GRCh37 length")
    end

    it "quotes the contig as the file names it, so a b37 file reads 1 rather than chr1" do
      detection = described_class.detect(header("##contig=<ID=1,length=249250621>"))

      expect(detection.build).to eq("GRCh37")
      expect(detection.evidence).to eq("contig 1 is 249250621 bases, the GRCh37 length")
    end
  end

  describe ".check!" do
    it "passes GRCh38 through and returns the detection" do
      detection = described_class.check!(header("##contig=<ID=chr1,length=248956422>"))

      expect(detection.build).to eq("GRCh38")
    end

    it "passes an unreadable header through" do
      expect { described_class.check!(header("##fileformat=VCFv4.2")) }.not_to raise_error
    end

    it "refuses GRCh37 not declared as such, naming the build, the evidence and the way to lift it" do
      expect { described_class.check!(header("##reference=hg19")) }
        .to raise_error(AssemblyGuard::WrongAssembly, /GRCh37/) { |e|
          expect(e.detected).to eq("GRCh37")
          expect(e.message).to include("wrong locus")
          expect(e.message).to include("source_build=GRCh37")
        }
    end

    # Declaring GRCh37 is the submitter asking for the liftover.
    it "accepts GRCh37, or no signal, when GRCh37 is declared" do
      expect(described_class.check!(header("##reference=hg19"), source_build: "GRCh37").build).to eq("GRCh37")
      expect(described_class.check!(header("##fileformat=VCFv4.2"), source_build: "GRCh37")).to be_unknown
    end

    it "refuses a GRCh37 declaration the header contradicts" do
      expect { described_class.check!(header("##contig=<ID=chr1,length=248956422>"), source_build: "GRCh37") }
        .to raise_error(AssemblyGuard::WrongAssembly, /submitted as GRCh37 .* it is GRCh38 .* without the liftover/)
      expect { described_class.check!([ "##reference=file:///refs/chm13v2.0.fa" ], source_build: "GRCh37") }
        .to raise_error(AssemblyGuard::WrongAssembly, /T2T-CHM13 is not supported/)
    end
  end

  # Every length a table carries must differ from the same chromosome's length in
  # every other table, or a single contig line would not be sufficient evidence.
  # This is the assumption the whole class rests on, so it is asserted rather than
  # trusted — and it is what caught CHM13's chrM: CHM13v2.0 and GRCh38 both carry
  # the rCRS at 16,569, so listing it would have made a CHM13 file's chrM read as
  # evidence of GRCh38.
  it "has no chromosome whose length is shared by two builds" do
    tables = { described_class::GRCH38 => described_class::GRCH38_LENGTHS }
      .merge(described_class::REFUSED_LENGTHS)

    tables.to_a.combination(2) do |(build_a, a), (build_b, b)|
      shared = a.select { |label, length| b[label] == length }
      expect(shared).to be_empty, "#{build_a} and #{build_b} share #{shared.inspect}"
    end
  end

  it "covers the same chromosomes in every table, bar the one that cannot discriminate" do
    expect(described_class::GRCH37_LENGTHS.keys)
      .to match_array(described_class::GRCH38_LENGTHS.keys)
    # chrM deliberately absent from CHM13's table, and nothing else may be.
    expect(described_class::GRCH38_LENGTHS.keys - described_class::CHM13_LENGTHS.keys)
      .to eq([ "chrM" ])
  end

  # A different assembly of the same genome is the exact hazard this class exists
  # for: chr1:1,000,000 is a real locus in both and not the same one. Before this,
  # a CHM13 file matched no table, detected as unknown, and was ingested as GRCh38.
  describe "T2T-CHM13" do
    it "refuses a file whose chr1 is the CHM13 length" do
      expect { described_class.check!([ "##contig=<ID=chr1,length=248387328>" ]) }
        .to raise_error(described_class::WrongAssembly, /T2T-CHM13/)
    end

    it "refuses one that names the build in its reference line" do
      expect { described_class.check!([ "##reference=file:///refs/chm13v2.0.fa" ]) }
        .to raise_error(described_class::WrongAssembly, /T2T-CHM13/)
    end

    it "does not read chrM as GRCh38 evidence for a CHM13 file" do
      # Both builds carry the rCRS. The chrM line proves nothing either way, so
      # chr9 has to be what decides it — which it cannot if chrM claimed GRCh38
      # first, since GRCh38 evidence is remembered and a refusal ends the scan.
      detection = described_class.detect([
        "##contig=<ID=chrM,length=16569>",
        "##contig=<ID=chr9,length=150617247>"
      ])

      expect(detection.build).to eq(described_class::CHM13)
    end
  end

  describe "wired into the ingester" do
    def write_vcf(dir, *header_lines)
      path = File.join(dir, "in.vcf")
      File.write(path, (header_lines + [
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1",
        "chr1\t100\t.\tA\tG\t50\tPASS\t.\tGT:DP:GQ\t0/1:20:40"
      ]).join("\n") + "\n")
      path
    end

    def ingest(path)
      job = Job.create!(job_type: :vcf_file, status: :running, genome_file_path: path)
      VcfTableIngester.new(job).ingest!
    end

    it "refuses a GRCh37 file before creating a run or reading a data row" do
      Dir.mktmpdir do |dir|
        path = write_vcf(dir, "##fileformat=VCFv4.2", "##contig=<ID=chr1,length=249250621>")

        expect { ingest(path) }.to raise_error(AssemblyGuard::WrongAssembly)
        # The point of guarding at the header: nothing was written to undo.
        expect(AnalysisRun.count).to eq(0)
        expect(Allele.count).to eq(0)
      end
    end

    it "records how the build was established on a run that passes" do
      Dir.mktmpdir do |dir|
        run = ingest(write_vcf(dir, "##fileformat=VCFv4.2",
                               "##contig=<ID=chr1,length=248956422>"))

        receipt = run.tool_versions["_assembly"]
        expect(receipt["detected"]).to eq("GRCh38")
        expect(receipt["evidence"]).to include("248956422")
        expect(receipt["declared"]).to eq(Grch38Contigs::ASSEMBLY_ACCESSION)
      end
    end

    # The distinction the receipt exists to preserve: proved, versus assumed.
    it "records a null detection when the header proved nothing" do
      Dir.mktmpdir do |dir|
        run = ingest(write_vcf(dir, "##fileformat=VCFv4.2"))

        receipt = run.tool_versions["_assembly"]
        expect(receipt["detected"]).to be_nil
        expect(receipt["declared"]).to eq(Grch38Contigs::ASSEMBLY_ACCESSION)
      end
    end
  end
end
