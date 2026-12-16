require "rails_helper"
require "zlib"
require "tmpdir"

# Exercises the native VCF producer against a real slice of the GIAB HG002 release
# (spec/fixtures/variants/hg002_slice.vcf — verbatim header + 20 real records).
RSpec.describe VcfTableIngester do
  let(:fixture) { Rails.root.join("spec/fixtures/variants/hg002_slice.vcf").to_s }

  def ingest(path)
    job = Job.create!(job_type: :vcf_file, status: :running, genome_file_path: path)
    described_class.new(job).ingest!
  end

  it "ingests a real single-sample VCF as a singleton run" do
    run = ingest(fixture)

    expect(run.annotation_provider).to eq(AnalysisRun::PROVIDER_NATIVE)
    expect(run.study_design).to eq(AnalysisRun::SINGLETON)
    expect(run.samples.pluck(:name)).to eq([ "HG002" ])
    # "HG002" carries no _C_/_M_/_F_ hint, but a single-sample run does not need
    # one: with one sample there is no relationship to infer, and Sample's own
    # contract says a singleton's sample is the proband. Leaving it nil is not the
    # cautious choice, it is a broken one - every `sample: "proband"` predicate in
    # the cascade becomes unresolvable, so a singleton upload reports NOT EVALUATED
    # on a run that carries everything the pass needs.
    expect(run.samples.first.pedigree_role).to eq(Sample::PROBAND)
    expect(run.joint_called).to be_nil                        # single sample: N/A
  end

  it "loads every record with no rejections and reconciled counts" do
    run = ingest(fixture)

    expect(run.records_in).to eq(20)
    expect(run.records_loaded).to eq(20)
    expect(run.records_rejected).to eq(0)
    expect(run.alleles.count).to eq(20)
    expect(run.variant_calls.count).to eq(20)
    expect(run.run_variants.count).to eq(20)
  end

  it "parses genotype, zygosity, phasing and allele depths correctly" do
    run = ingest(fixture)
    allele = Allele.find_by!(chromosome_accession: "NC_000001.11", pos: 89177, ref: "A", alt: "G")
    call = VariantCall.find_by!(allele: allele, analysis_run: run)

    expect(allele.variant_class).to eq(Allele::SNV)
    expect(call.genotype).to eq("1|1")
    expect(call.zygosity).to eq(VariantCall::HOM_ALT)
    expect(call.phased).to be(true)
    expect(call.allele_depth_ref).to eq(0)
    expect(call.allele_depth_alt).to eq(2)
  end

  it "preserves unmapped INFO fields in run_variants.extra" do
    run = ingest(fixture)
    allele = Allele.find_by!(chromosome_accession: "NC_000001.11", pos: 89177, ref: "A", alt: "G")
    rv = RunVariant.find_by!(allele: allele, analysis_run: run)

    expect(rv.extra).to include("LCR")          # LCR=0 in the real record's INFO
    expect(rv.filter_status).to be_nil          # "." FILTER in this slice
  end

  it "reports only the fields the file actually carries in available_fields" do
    run = ingest(fixture)
    # FORMAT is GT:AD, no INFO QC — so VQSLOD etc. must be absent (Stage B reports
    # "field unavailable in this run" rather than matching nothing).
    expect(run.available_fields).to include("zygosity", "genotype", "allele_depth_alt")
    expect(run.available_fields).not_to include("vqslod", "site_depth")
  end

  # An INFO key with no canonical column is still filterable, under an `info.`
  # namespace resolving to run_variants.extra. Without this the caller's own
  # quality vocabulary is parsed, stored, and unreachable — which is exactly the
  # state the GIAB trio was in: no GATK annotations to filter on, and its own
  # far better `platforms`/`difficultregion` evidence sitting in a jsonb column
  # that nothing could name.
  it "publishes unmapped INFO keys under the info. namespace" do
    run = ingest(fixture)

    expect(run.available_fields).to include("info.LCR", "info.TRFperiod", "info.RM_repeat")
  end

  it "does not publish an INFO key twice when it has a canonical column" do
    # hg002_slice declares none of the mapped INFO keys, so this needs a header
    # that does — otherwise the assertion passes without testing anything.
    Dir.mktmpdir do |dir|
      path = File.join(dir, "mapped_info.vcf")
      File.write(path, <<~VCF)
        ##fileformat=VCFv4.2
        ##INFO=<ID=DP,Number=1,Type=Integer,Description="Depth">
        ##INFO=<ID=VQSLOD,Number=1,Type=Float,Description="Log odds">
        ##INFO=<ID=platforms,Number=1,Type=Integer,Description="Platform count">
        ##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
        #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tHG001
        chr1\t100000\t.\tA\tG\t50\tPASS\tDP=30;VQSLOD=12.4;platforms=4\tGT\t0/1
      VCF

      run = ingest(path)

      # DP and VQSLOD map to canonical columns. Publishing info.DP alongside
      # site_depth would give one value two names, and a cascade could disagree
      # with itself about which to filter on.
      expect(run.available_fields).to include("site_depth", "vqslod", "info.platforms")
      expect(run.available_fields).not_to include("info.DP", "info.VQSLOD")
    end
  end

  # The published cascade filters on the ref:alt read ratio, and almost no caller
  # writes a VAF field — GIAB writes neither VAF nor AF. Every one of them writes
  # AD, which is the same measurement one division away, so the predicate was
  # unevaluable over data that contained the answer.
  describe "deriving VAF from AD" do
    def ingest_inline(sample_column, format: "GT:AD:DP")
      Dir.mktmpdir do |dir|
        path = File.join(dir, "vaf.vcf")
        File.write(path, <<~VCF)
          ##fileformat=VCFv4.2
          ##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
          ##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">
          ##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">
          ##FORMAT=<ID=VAF,Number=1,Type=Float,Description="Allele fraction">
          #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tHG001
          chr1\t100000\t.\tA\tG\t50\tPASS\t.\t#{format}\t#{sample_column}
        VCF
        run = ingest(path)
        yield VariantCall.find_by!(analysis_run: run), run
      end
    end

    # The denominator is the summed AD, not DP. DP counts reads at the site
    # including ones supporting neither allele, so a DP denominator understates
    # the ratio exactly where filtering on it matters: here it would give 0.167
    # and slip under the published 0.25 cut-off that the real ratio clears.
    it "divides by the summed allele depths, not by DP" do
      ingest_inline("0/1:30,10:60") do |call, _run|
        expect(call.vaf).to eq(0.25)
        expect(call.allele_depth_ref).to eq(30)
        expect(call.allele_depth_alt).to eq(10)
      end
    end

    it "prefers an explicit VAF field over the derivation" do
      ingest_inline("0/1:30,10:60:0.9", format: "GT:AD:DP:VAF") do |call, _run|
        expect(call.vaf).to eq(0.9)
      end
    end

    # No reads is no measurement. A 0.0 here would read as "we looked and the alt
    # is absent", which is a different and false claim.
    it "reports no VAF rather than zero when there are no reads" do
      ingest_inline("./.:0,0:0") do |call, _run|
        expect(call.vaf).to be_nil
      end
    end

    it "publishes every field AD yields, not just the alt depth" do
      ingest_inline("0/1:30,10:60") do |_call, run|
        expect(run.available_fields).to include("allele_depth_ref", "allele_depth_alt", "vaf")
      end
    end

    it "makes the published ref:alt predicate evaluable" do
      ingest_inline("0/1:30,10:60") do |_call, run|
        result = FilterSetEvaluator.new(
          run, { "field" => "vaf", "op" => "gte", "value" => 0.25, "sample" => "proband" }
        ).evaluate

        expect(result).to be_evaluable
        expect(result.count).to eq(1)
      end
    end
  end

  it "makes a published INFO key actually evaluable, not merely listed" do
    run = ingest(fixture)
    result = FilterSetEvaluator.new(
      run, { "field" => "info.LCR", "op" => "present" }
    ).evaluate

    expect(result).to be_evaluable
    expect(result.count).to be_positive
  end

  it "reads a gzipped VCF via the full-bgzip-safe streaming path" do
    Dir.mktmpdir do |dir|
      gz = File.join(dir, "slice.vcf.gz")
      Zlib::GzipWriter.open(gz) { |w| w.write(File.read(fixture)) }
      run = ingest(gz)
      expect(run.records_loaded).to eq(20)
    end
  end

  it "uses INFO/END and SVTYPE for symbolic structural alleles" do
    Dir.mktmpdir do |dir|
      path = File.join(dir, "structural.vcf")
      File.write(path, <<~VCF)
        ##fileformat=VCFv4.2
        ##contig=<ID=chr1,length=248956422>
        ##INFO=<ID=END,Number=1,Type=Integer,Description="End position">
        ##INFO=<ID=SVTYPE,Number=1,Type=String,Description="SV type">
        ##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
        #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tPROBAND
        chr1\t10000\tdeletion-1\tN\t<DEL>\t60\tPASS\tEND=12500;SVTYPE=DEL\tGT\t0/1
      VCF

      run = ingest(path)
      allele = run.alleles.sole

      expect(allele.variant_class).to eq(Allele::DEL)
      expect(allele.end_pos).to eq(12_500)
      expect(run.variant_calls.sole.zygosity).to eq(VariantCall::HET)
    end
  end

  # Autovacuum analyzes at roughly 10% of a table changed. A 29,000-variant run
  # adds 0.18% to a variant_calls holding 16 million, so after the first large run
  # every later one plans against statistics that predate it. CompoundHetDeriver's
  # candidate query took twenty minutes on run 4 for that reason and 0.2 seconds
  # after a single ANALYZE.
  describe "planner statistics" do
    it "refreshes them for every table the ingest loaded" do
      analyzed = []
      allow_any_instance_of(ActiveRecord::ConnectionAdapters::AbstractAdapter)
        .to receive(:execute).and_wrap_original do |original, sql, *rest|
          analyzed << sql[/\AANALYZE (\w+)/, 1] if sql.to_s.start_with?("ANALYZE")
          original.call(sql, *rest)
        end

      ingest(fixture)

      expect(analyzed).to include(*VariantTableIngester::ANALYZED_TABLES)
    end

    # A read-only replica or a restricted role cannot ANALYZE. The run is loaded
    # and correct either way, and failing the ingest over a statistics refresh
    # would throw away the expensive part for the cheap part.
    it "does not fail the ingest when it cannot" do
      allow_any_instance_of(ActiveRecord::ConnectionAdapters::AbstractAdapter)
        .to receive(:execute).and_wrap_original do |original, sql, *rest|
          raise ActiveRecord::StatementInvalid, "permission denied" if sql.to_s.start_with?("ANALYZE")

          original.call(sql, *rest)
        end

      expect { ingest(fixture) }.not_to raise_error
    end
  end

  # VCF's `*` ALT is a placeholder: the allele is absent because an upstream
  # deletion removed it. The REF/ALT length rules read it as a substitution when
  # REF is one base and as a deletion when it is longer, so run 5's 765 of them
  # came in as 118 DEL and 647 SNV — each one the upstream deletion counted twice.
  describe "the spanning-deletion ALT" do
    it "is classified as neither a deletion nor a substitution" do
      ingester = VariantTableIngester.allocate

      expect(ingester.send(:classify_variant, "ACGT", "*")).to eq(Allele::SPANNING)
      expect(ingester.send(:classify_variant, "A", "*")).to eq(Allele::SPANNING)
    end

    it "leaves the real deletion and substitution rules alone" do
      ingester = VariantTableIngester.allocate

      expect(ingester.send(:classify_variant, "A", "G")).to eq(Allele::SNV)
      expect(ingester.send(:classify_variant, "ACGT", "A")).to eq(Allele::DEL)
      expect(ingester.send(:classify_variant, "A", "ACGT")).to eq(Allele::INS)
      expect(ingester.send(:classify_variant, "N", "<DEL>", "DEL")).to eq(Allele::DEL)
    end
  end

  # The ALT says what a symbolic allele is; SVTYPE often says less. DRAGEN's CNV
  # caller writes `<DEL>`/`<DUP>` with SVTYPE=CNV and GATK gCNV writes them with no
  # SVTYPE, and read SVTYPE-first both became direction-less CNVs; Manta's `<INS>`
  # and ExpansionHunter's `<STR12>` became copy-number calls too.
  describe "symbolic ALTs" do
    let(:ingester) { VariantTableIngester.allocate }

    it "reads the class from the ALT before SVTYPE" do
      expect(ingester.send(:classify_variant, "N", "<DEL>", "CNV")).to eq(Allele::DEL)
      expect(ingester.send(:classify_variant, "N", "<DUP>", "CNV")).to eq(Allele::DUP)
      expect(ingester.send(:classify_variant, "N", "<DEL>", nil)).to eq(Allele::DEL)
      expect(ingester.send(:classify_variant, "G", "<DUP:TANDEM>", "DUP")).to eq(Allele::DUP)
      expect(ingester.send(:classify_variant, "G", "<DEL:ME:ALU>", nil)).to eq(Allele::DEL)
      expect(ingester.send(:classify_variant, "G", "<INS>", "INS")).to eq(Allele::INS)
      expect(ingester.send(:classify_variant, "G", "<INV>", nil)).to eq(Allele::INV)
      expect(ingester.send(:classify_variant, "G", "<CNV>", "CNV")).to eq(Allele::CNV)
      expect(ingester.send(:classify_variant, "G", "<STR12>", "STR")).to eq(Allele::STR)
      expect(ingester.send(:classify_variant, "G", "<CN0>", nil)).to eq(Allele::DEL)
      expect(ingester.send(:classify_variant, "G", "<CN3>", nil)).to eq(Allele::DUP)
    end

    it "falls back to SVTYPE, and to CNV, only for an ALT that says nothing" do
      expect(ingester.send(:classify_variant, "G", "<SOMETHING>", "INV")).to eq(Allele::INV)
      expect(ingester.send(:classify_variant, "G", "<SOMETHING>", nil)).to eq(Allele::CNV)
    end

    # Two deletions from one base, one 4 kb and one 8 kb, are two events. Keyed
    # without END they were one allele, and in a trio the second person's call
    # was dropped as a repeat.
    it "keys a symbolic allele by its END as well, and a sequence allele as before" do
      key = { assembly_accession: "GCF_000001405.40", chromosome_accession: "NC_000001.11", pos: 1000, ref: "A" }
      expect(Allele.canonical_hash(**key, alt: "<DEL>", end_pos: 5000))
        .not_to eq(Allele.canonical_hash(**key, alt: "<DEL>", end_pos: 9000))
      expect(Allele.canonical_hash(**key, alt: "G", end_pos: 1000)).to eq(Allele.canonical_hash(**key, alt: "G"))
    end

    it "loads two deletions from one base with different ends as two alleles" do
      Dir.mktmpdir do |dir|
        path = File.join(dir, "cnv.vcf")
        File.write(path, <<~VCF)
          ##fileformat=VCFv4.2
          ##INFO=<ID=END,Number=1,Type=Integer,Description="End">
          ##INFO=<ID=SVTYPE,Number=1,Type=String,Description="SV type">
          ##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
          #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tP\tM
          chr1\t10000\ta\tN\t<DEL>\t60\tPASS\tEND=14000;SVTYPE=CNV\tGT\t0/1\t./.
          chr1\t10000\tb\tN\t<DEL>\t60\tPASS\tEND=18000;SVTYPE=CNV\tGT\t./.\t0/1
        VCF
        run = ingest(path)

        alleles = Allele.where(id: run.run_variants.select(:allele_id)).order(:end_pos)
        expect(alleles.map { |a| [ a.end_pos, a.variant_class ] }).to eq([ [ 14_000, Allele::DEL ], [ 18_000, Allele::DEL ] ])
      end
    end
  end

  # What a call is when its genotype is half-called, a gVCF block slipped
  # through, or the depth is only a gVCF block's minimum.
  describe "genotypes and depths from other callers" do
    def ingest_records(*records, format: "GT:DP")
      Dir.mktmpdir do |dir|
        path = File.join(dir, "calls.vcf")
        File.write(path, <<~VCF)
          ##fileformat=VCFv4.2
          ##INFO=<ID=END,Number=1,Type=Integer,Description="End">
          ##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
          ##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">
          ##FORMAT=<ID=MIN_DP,Number=1,Type=Integer,Description="Block minimum depth">
          ##FORMAT=<ID=EUGLID_REF,Number=1,Type=Integer,Description="Reference segment">
          #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1
          #{records.map { |r| r.sub('FMT', format) }.join("\n")}
        VCF
        yield ingest(path)
      end
    end

    # DRAGEN writes ./1 for a copy-number gain. Read as haploid it was HEMI on an
    # autosome, and ./0 was HOM_REF: a confident absence from one called allele.
    it "reads a half-called genotype as a carrier, or as nothing, never as haploid" do
      ingest_records("chr1\t100\t.\tA\tG\t50\tPASS\t.\tFMT\t./1:30", "chr1\t200\t.\tA\tG\t50\tPASS\t.\tFMT\t./0:30") do |run|
        calls = VariantCall.joins(:allele).where(analysis_run_id: run.id).order("alleles.pos").pluck(:zygosity)
        expect(calls).to eq([ VariantCall::HET, VariantCall::MISSING ])
      end
      expect(VariantCall.zygosity_from_gt("./1")).to eq(VariantCall::HET)
      expect(VariantCall.zygosity_from_gt("./0")).to eq(VariantCall::MISSING)
      expect(VariantCall.zygosity_from_gt("1")).to eq(VariantCall::HEMI)
    end

    it "never loads a gVCF reference block as a variant" do
      ingest_records("chr1\t100\t.\tA\t<NON_REF>\t.\tPASS\tEND=150\tFMT\t0/0:30",
                     "chr1\t160\t.\tA\tG,<*>\t50\tPASS\t.\tFMT\t0/1:30") do |run|
        expect(Allele.where(id: run.run_variants.select(:allele_id)).pluck(:alt)).to eq([ "G" ])
        expect(run.records_rejected).to eq(1)
      end
    end

    # Normalization reads a no-call as reference where the person's own
    # copy-number file covers the event with a copy-neutral segment, and marks it
    # FORMAT/EUGLID_REF=1: the mark is what lets inheritance trust a call with no
    # depth or quality.
    it "keeps normalization's reference-segment mark on the call" do
      ingest_records("chr1\t100\t.\tA\tG\t50\tPASS\t.\tFMT\t0/0:1",
                     "chr1\t200\t.\tA\tG\t50\tPASS\t.\tFMT\t0/0:.", format: "GT:EUGLID_REF") do |run|
        calls = VariantCall.joins(:allele).where(analysis_run_id: run.id).order("alleles.pos")
        expect(calls.map(&:format_fields)).to eq([ { "EUGLID_REF" => 1 }, {} ])
        expect(calls.map { |c| c.confident_hom_ref?(min_depth: 10, min_gq: 20) }).to eq([ true, false ])
      end
    end

    it "takes a gVCF block's minimum depth when there is no DP" do
      ingest_records("chr1\t100\t.\tA\tG\t50\tPASS\t.\tFMT\t0/1:.:22", format: "GT:DP:MIN_DP") do |run|
        expect(VariantCall.find_by!(analysis_run_id: run.id).depth).to eq(22)
      end
    end
  end

  # Found by ingesting the first real GATK callset this pipeline had ever seen
  # (1000 Genomes high-coverage chr21), which failed with "All objects being
  # inserted must have the same keys" partway through — after that batch's alleles
  # were already written.
  #
  # GIAB could never have caught it. Its releases carry none of the mapped INFO
  # fields, so the site-QC hash was always exactly two keys and could not vary.
  # Any caller that emits VQSLOD on recalibrated sites only, or MQRankSum only
  # where both alleles have reads, produces a batch insert_all refuses. GATK does
  # both.
  describe "records that do not all carry the same INFO fields" do
    def write_vcf(dir, *records)
      path = File.join(dir, "mixed.vcf")
      File.write(path, ([
        "##fileformat=VCFv4.2",
        "##contig=<ID=chr1,length=248956422>",
        %(##INFO=<ID=VQSLOD,Number=1,Type=Float,Description="VQSR log odds">),
        %(##INFO=<ID=MQRankSum,Number=1,Type=Float,Description="Mapping quality rank sum">),
        %(##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">),
        %(##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">),
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1"
      ] + records).join("\n") + "\n")
      path
    end

    it "ingests a batch whose rows carry different INFO keys" do
      Dir.mktmpdir do |dir|
        path = write_vcf(dir,
          "chr1\t100\t.\tA\tG\t50\tPASS\tVQSLOD=12.5;MQRankSum=0.3\tGT:DP\t0/1:20",
          "chr1\t200\t.\tC\tT\t50\tPASS\tVQSLOD=3.1\tGT:DP\t0/1:20",
          "chr1\t300\t.\tG\tA\t50\tPASS\t.\tGT:DP\t0/1:20")

        run = nil
        expect { run = ingest(path) }.not_to raise_error
        expect(run.records_loaded).to eq(3)
      end
    end

    it "records a value where the row had one and NULL where it did not" do
      Dir.mktmpdir do |dir|
        path = write_vcf(dir,
          "chr1\t100\t.\tA\tG\t50\tPASS\tVQSLOD=12.5;MQRankSum=0.3\tGT:DP\t0/1:20",
          "chr1\t200\t.\tC\tT\t50\tPASS\tVQSLOD=3.1\tGT:DP\t0/1:20")
        run = ingest(path)

        by_pos = run.run_variants.joins(:allele).order("alleles.pos")
        expect(by_pos.map(&:vqslod)).to eq([ 12.5, 3.1 ])
        # NULL, not 0.0 — the site has no rank sum, which is not the same claim as
        # a rank sum of zero, and the cascade filters on this field.
        expect(by_pos.map(&:mq_rank_sum)).to eq([ 0.3, nil ])
      end
    end

    # The header is what declares a field, not the rows. A file that declares
    # VQSLOD must offer it as filterable even on a run where some rows lack a
    # value, or the cascade reports NOT EVALUATED over data that is present.
    it "still declares a header-declared field the rows only sometimes carry" do
      Dir.mktmpdir do |dir|
        path = write_vcf(dir,
          "chr1\t100\t.\tA\tG\t50\tPASS\t.\tGT:DP\t0/1:20")

        expect(ingest(path).available_fields).to include("vqslod", "mq_rank_sum")
      end
    end
  end
  # A deploy's restart kills the decompressor partway, and the pipe closing reads
  # exactly like the end of the file. GIAB's Han trio (29 October) was marked
  # loaded at 1,243,645 of its 7 million records.
  describe "a decompressor killed before the end of the file" do
    let(:gz) do
      File.join(Dir.mktmpdir, "slice.vcf.gz").tap do |path|
        Zlib::GzipWriter.open(path) { |out| out.write(File.read(fixture)) }
      end
    end

    it "fails the ingest rather than marking a partial file loaded" do
      allow(IO).to receive(:popen).and_wrap_original do |original, command, *rest|
        original.call([ "sh", "-c", 'gzip -dc "$1"; kill -TERM $$', "sh", command.last ], *rest)
      end

      expect { ingest(gz) }.to raise_error(VariantTableIngester::Error, /interrupted \(signal 15\)/)
    end

    it "still allows the early stop a capped ingest makes on purpose" do
      job = Job.create!(job_type: :vcf_file, status: :running, genome_file_path: gz)

      expect(described_class.new(job, max_records: 2).ingest!.records_in).to eq(2)
    end
  end

  # run_variants and variant_calls are COPYed with no conflict clause, so the
  # ingester itself has to guarantee each allele is written once per run, and
  # existing alleles are found by position rather than re-inserted.
  describe "alleles across batches" do
    def write_vcf(dir, *records)
      path = File.join(dir, "batches.vcf")
      File.write(path, ([
        "##fileformat=VCFv4.2",
        "##contig=<ID=chr1,length=248956422>",
        %(##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">),
        %(##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">),
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1"
      ] + records).join("\n") + "\n")
      path
    end

    def ingest_file(path)
      described_class.new(Job.create!(job_type: :vcf_file, status: :running, genome_file_path: path)).ingest!
    end

    before { stub_const("VariantTableIngester::BATCH_SIZE", 2) }

    it "writes a repeated allele once, keeping the first record, when the repeat is in a later batch" do
      Dir.mktmpdir do |dir|
        run = ingest_file(write_vcf(dir,
          "chr1\t100\t.\tA\tG\t50\tPASS\t.\tGT:DP\t0/1:20",
          "chr1\t200\t.\tC\tT\t50\tPASS\t.\tGT:DP\t0/1:21",
          "chr1\t100\t.\tA\tG\t50\tPASS\t.\tGT:DP\t1/1:99",
          "chr1\t300\t.\tG\tA\t50\tPASS\t.\tGT:DP\t0/1:22"))

        expect(run.run_variants.count).to eq(3)
        expect(run.records_loaded).to eq(3)
        expect(run.variant_calls.joins(:allele).where(alleles: { pos: 100 }).pluck(:depth)).to eq([ 20 ])
      end
    end

    it "reuses an allele another run created, and creates only the new ones" do
      Dir.mktmpdir do |dir|
        first = ingest_file(write_vcf(dir,
          "chr1\t100\t.\tA\tG\t50\tPASS\t.\tGT:DP\t0/1:20",
          "chr1\t200\t.\tC\tT\t50\tPASS\t.\tGT:DP\t0/1:21"))
        existing = first.alleles.pluck(:id).sort

        second = ingest_file(write_vcf(dir,
          "chr1\t100\t.\tA\tG\t50\tPASS\t.\tGT:DP\t0/1:30",
          "chr1\t100\t.\tA\tC\t50\tPASS\t.\tGT:DP\t0/1:31",
          "chr1\t200\t.\tC\tT\t50\tPASS\t.\tGT:DP\t0/1:32"))

        expect(second.alleles.count).to eq(3)
        expect(second.alleles.where(id: existing).count).to eq(2)
        expect(Allele.where(chromosome_accession: "NC_000001.11", pos: 100).pluck(:alt)).to contain_exactly("G", "C")
      end
    end

    it "finds alleles by hash when a batch spans more than the position window" do
      stub_const("VariantTableIngester::KNOWN_ALLELE_WINDOW", 50)
      Dir.mktmpdir do |dir|
        first = ingest_file(write_vcf(dir,
          "chr1\t100\t.\tA\tG\t50\tPASS\t.\tGT:DP\t0/1:20",
          "chr1\t900\t.\tC\tT\t50\tPASS\t.\tGT:DP\t0/1:21"))

        second = ingest_file(write_vcf(dir,
          "chr1\t100\t.\tA\tG\t50\tPASS\t.\tGT:DP\t0/1:30",
          "chr1\t900\t.\tC\tT\t50\tPASS\t.\tGT:DP\t0/1:31"))

        expect(second.alleles.pluck(:id).sort).to eq(first.alleles.pluck(:id).sort)
      end
    end
  end

  # The labels are written as each record loads rather than by a second pass over
  # the run, and they have to be the labels that pass would have written. So every
  # branch of the truth table is loaded once, then derived again from the stored
  # calls by InheritanceDeriver, and the two are compared row for row.
  describe "inheritance at ingest" do
    let(:roles) { { "P" => Sample::PROBAND, "M" => Sample::MOTHER, "F" => Sample::FATHER } }

    def write_trio(dir)
      path = File.join(dir, "trio.vcf")
      records = [
        "chr1\t100\t.\tA\tG\t50\tPASS\t.\tGT:DP:GQ\t0/1:30:99\t0/0:30:99\t0/0:30:99",   # de novo
        "chr1\t200\t.\tA\tG\t50\tPASS\t.\tGT:DP:GQ\t0/1:30:99\t./.:.:.\t0/0:30:99",     # de novo, mother a no-call
        "chr1\t300\t.\tA\tG\t50\tPASS\t.\tGT:DP:GQ\t0/1:30:99\t0/0:4:99\t0/0:30:99",    # de novo, mother too shallow
        "chr1\t400\t.\tA\tG\t50\tPASS\t.\tGT:DP:GQ\t0/1:30:99\t0/1:30:99\t0/0:30:99",   # maternal
        "chr1\t500\t.\tA\tG\t50\tPASS\t.\tGT:DP:GQ\t0/1:30:99\t0/0:30:99\t0/1:30:99",   # paternal
        "chr1\t600\t.\tA\tG\t50\tPASS\t.\tGT:DP:GQ\t0/1:30:99\t0/1:30:99\t./.:.:.",     # inherited, father unknown
        "chr1\t700\t.\tA\tG\t50\tPASS\t.\tGT:DP:GQ\t1/1:30:99\t0/1:30:99\t0/1:30:99",   # homozygous recessive
        "chr1\t800\t.\tA\tG\t50\tPASS\t.\tGT:DP:GQ\t0/0:30:99\t0/1:30:99\t0/1:30:99",   # proband does not carry it
        "chrX\t900\t.\tA\tG\t50\tPASS\t.\tGT:DP:GQ\t1:30:99\t0/1:30:99\t0:30:99"         # X-linked
      ]
      File.write(path, ([
        "##fileformat=VCFv4.2",
        "##contig=<ID=chr1,length=248956422>",
        "##contig=<ID=chrX,length=156040895>",
        %(##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">),
        %(##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">),
        %(##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">),
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tP\tM\tF"
      ] + records).join("\n") + "\n")
      path
    end

    def labels(run) = run.run_variants.joins(:allele).order("alleles.pos").pluck("alleles.pos", :inheritance).to_h

    it "writes exactly the labels a separate derivation writes, on every branch" do
      stub_const("VariantTableIngester::BATCH_SIZE", 4)
      Dir.mktmpdir do |dir|
        job = Job.create!(job_type: :vcf_file, status: :running, genome_file_path: write_trio(dir))
        run = described_class.new(job, sample_roles: roles).ingest!
        at_ingest = labels(run)

        expect(at_ingest).to eq(
          100 => RunVariant::DE_NOVO, 200 => RunVariant::DE_NOVO_UNCONFIRMED,
          300 => RunVariant::DE_NOVO_UNCONFIRMED, 400 => RunVariant::MATERNAL,
          500 => RunVariant::PATERNAL, 600 => RunVariant::INHERITED,
          700 => RunVariant::HOM_RECESSIVE, 800 => nil, 900 => RunVariant::X_LINKED
        )

        run.run_variants.update_all(inheritance: nil)
        InheritanceDeriver.new(run).derive!
        expect(labels(run)).to eq(at_ingest)
      end
    end

    it "records the tally, so the job does not derive the run a second time" do
      Dir.mktmpdir do |dir|
        job = Job.create!(job_type: :vcf_file, status: :running, genome_file_path: write_trio(dir))
        run = described_class.new(job, sample_roles: roles).ingest!

        expect(run.tool_versions.dig("_ingest", "inheritance")).to include(RunVariant::DE_NOVO => 1, RunVariant::DE_NOVO_UNCONFIRMED => 2)
        expect(InheritanceDeriver).not_to receive(:new)
        expect(InheritanceDeriver.ensure!(run)).to eq(run.tool_versions.dig("_ingest", "inheritance"))
      end
    end

    it "leaves a singleton unlabelled and unrecorded, so a derivation still runs for it" do
      run = ingest(fixture)

      expect(run.run_variants.where.not(inheritance: nil)).to be_empty
      expect(run.tool_versions["_ingest"]).not_to have_key("inheritance")
      expect(InheritanceDeriver.ensure!(run)).to eq({})
    end
  end
end

# The parallel path forks workers that write over their own connections, which
# cannot see or join a test transaction. So this runs without one, and removes
# what it wrote.
RSpec.describe VcfTableIngester, "in worker processes" do
  self.use_transactional_tests = false

  let(:roles) { { "P" => Sample::PROBAND, "M" => Sample::MOTHER, "F" => Sample::FATHER } }
  let(:jobs) { [] }

  after do
    AnalysisRun.where(job_id: jobs.map(&:id)).find_each(&:destroy!)
    Job.where(id: jobs.map(&:id)).delete_all
    Allele.where(chromosome_accession: %w[NC_000001.11 NC_000002.12 NC_000023.11]).where(pos: 1..60_000_000).delete_all
  end

  # Three contigs, positions spread over many 64 kb blocks so every worker gets
  # some, an allele repeated far from its first record (only routing by position
  # keeps the two in one worker), a split multi-allelic site, and a rejected row.
  def write_trio(dir)
    rows = []
    { "chr1" => 1, "chr2" => 2, "chrX" => 3 }.each do |chrom, salt|
      40.times do |i|
        pos = 100_000 + (i * 1_000_003) + salt
        proband = chrom == "chrX" ? "1" : %w[0/1 1/1 0/1 0/0][i % 4]
        mother = %w[0/0 0/1 0/1 0/1][i % 4]
        father = chrom == "chrX" ? "0" : %w[0/0 0/1 0/0 0/1][i % 4]
        rows << "#{chrom}\t#{pos}\t.\tA\tG\t50\tPASS\t.\tGT:DP:GQ\t#{proband}:30:99\t#{mother}:30:99\t#{father}:30:99"
      end
    end
    rows.insert(80, "chr1\t100001\t.\tA\tG\t50\tPASS\t.\tGT:DP:GQ\t1/1:31:99\t0/1:31:99\t0/1:31:99")
    rows << "chr2\t200000\t.\tA\tC,T\t50\tPASS\t.\tGT:DP:GQ\t1/2:30:99\t0/1:30:99\t0/2:30:99"
    rows << "chrUn_fake\t5\t.\tA\tG\t50\tPASS\t.\tGT:DP:GQ\t0/1:30:99\t0/0:30:99\t0/0:30:99"
    path = File.join(dir, "trio.vcf")
    File.write(path, ([
      "##fileformat=VCFv4.2",
      "##contig=<ID=chr1,length=248956422>", "##contig=<ID=chr2,length=242193529>",
      "##contig=<ID=chrX,length=156040895>",
      %(##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">),
      %(##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">),
      %(##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">),
      "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tP\tM\tF"
    ] + rows).join("\n") + "\n")
    path
  end

  def ingest(path, workers:)
    job = Job.create!(job_type: :vcf_file, status: :running, genome_file_path: path)
    jobs << job
    described_class.new(job, sample_roles: roles, workers: workers).ingest!
  end

  def loaded(run)
    run.run_variants.joins(:allele).pluck("alleles.allele_hash", :inheritance).sort
  end

  def calls(run)
    run.variant_calls.joins(:allele, :sample)
       .pluck("alleles.allele_hash", "samples.name", :genotype, :depth).sort
  end

  it "loads exactly what one process loads: rows, calls, labels and counts" do
    stub_const("VariantTableIngester::BATCH_SIZE", 7)
    Dir.mktmpdir do |dir|
      path = write_trio(dir)
      serial = ingest(path, workers: 1)
      parallel = ingest(path, workers: 3)

      expect(parallel.records_in).to eq(serial.records_in)
      expect(parallel.records_loaded).to eq(serial.records_loaded)
      expect(parallel.records_rejected).to eq(serial.records_rejected).and eq(1)
      expect(loaded(parallel)).to eq(loaded(serial))
      expect(calls(parallel)).to eq(calls(serial))
      expect(parallel.tool_versions.dig("_ingest", "inheritance"))
        .to eq(serial.tool_versions.dig("_ingest", "inheritance"))
      # The repeat kept its first record (depth 30), as on the serial path.
      expect(calls(parallel).map(&:last)).not_to include(31)
    end
  end

  it "fails the ingest, naming the worker, when one fails" do
    allow(BulkCopy).to receive(:copy!).and_raise(ActiveRecord::StatementInvalid, "disk full")
    Dir.mktmpdir do |dir|
      expect { ingest(write_trio(dir), workers: 2) }
        .to raise_error(VariantTableIngester::Error, /ingest failed in \d of 2 workers.*disk full/)
    end
  end

  # The spec's own counts are too small to need it: Marshal writes 300,000 with
  # bytes above 127, and a pipe in the default (UTF-8) encoding refused them.
  it "reports counts of any size back from a worker" do
    ingester = described_class.new(Job.new(job_type: :vcf_file), workers: 2)
    reader, writer = ingester.send(:open_channel)[:report]
    writer.write(Marshal.dump("loaded" => 300_000, "inheritance" => { RunVariant::DE_NOVO => 26_162 }))
    writer.close

    expect(Marshal.load(reader.read)).to eq("loaded" => 300_000, "inheritance" => { RunVariant::DE_NOVO => 26_162 }) # rubocop:disable Security/MarshalLoad
  end

  it "stays in one process inside a transaction, which forked workers could not join" do
    Dir.mktmpdir do |dir|
      path = write_trio(dir)
      expect(Process).not_to receive(:fork)
      ActiveRecord::Base.transaction do
        expect(ingest(path, workers: 3).records_loaded).to eq(122)
        raise ActiveRecord::Rollback
      end
    end
  end
end
