require "rails_helper"
require "stringio"
require "tmpdir"

# The parser behind annotations:build_structural.
#
# Its first run produced three wrong catalogs in a row — inner bounds instead of
# outer, every record emitted three times, and a percentage stored where every
# sibling catalog holds a fraction. None of those raise; they all produce a file
# that looks fine and answers overlap questions wrongly. Hence a spec on the
# parsing rather than on the plumbing.
RSpec.describe "annotations:build_structural" do
  before(:all) do
    Rails.application.load_tasks unless defined?(@tasks_loaded) && @tasks_loaded
    @tasks_loaded = true
  end

  let(:support) { StructuralCatalogTaskSupport }

  def gff(**overrides)
    attrs = {
      "ID" => "gssvG1", "variant_type" => "CNV", "variant_sub_type" => "Gain",
      "outer_start" => "10001", "inner_start" => "11649",
      "inner_end" => "86542", "outer_end" => "106394",
      "num_variants" => "42", "num_studies" => "2", "num_samples" => "41",
      "Studies" => "Perry2008", "Frequency" => "61.194%"
    }.merge(overrides)
    # Columns 4 and 5 are the *inner* bounds in this file — the trap the first
    # build fell into, so the fixture keeps them different from the outer ones.
    [ "chr1", "CNV", "copy_number_variation_region", attrs["inner_start"], attrs["inner_start"],
     ".", ".", ".", attrs.map { |k, v| "#{k}=#{v}" }.join(";") ].join("\t")
  end

  def rows(*lines)
    collected = []
    support.dgv_gold_rows(StringIO.new(lines.join("\n") + "\n")) { |row| collected << row }
    collected
  end

  describe "the interval" do
    # Two thirds of the previous catalog had start == end and could never
    # reciprocally overlap anything.
    it "spans the outer bounds, not the inner ones" do
      contig, start_pos, end_pos, = rows(gff).first

      expect(contig).to eq("chr1")
      expect(start_pos).to eq(10_000)   # 1-based 10001 -> 0-based half-open
      expect(end_pos).to eq(106_394)
    end

    it "never emits a zero-length interval from a collapsed inner range" do
      collapsed = gff("inner_start" => "50000", "inner_end" => "50000")

      _, start_pos, end_pos, = rows(collapsed).first

      expect(end_pos - start_pos).to be > 1
    end

    it "drops a record whose bounds do not describe an interval" do
      expect(rows(gff("outer_start" => "500", "outer_end" => "100"))).to be_empty
      expect(rows(gff("outer_start" => "0", "outer_end" => "100"))).to be_empty
      expect(rows(gff("outer_start" => "not-a-number", "outer_end" => "100"))).to be_empty
    end
  end

  describe "deduplication" do
    # The GFF3 names each variant on three lines — the merged region and its
    # inner-rank components — all with the same outer bounds.
    it "emits one row per gold-standard id" do
      emitted = rows(gff, gff, gff)

      expect(emitted.length).to eq(1)
    end

    it "still emits distinct ids" do
      emitted = rows(gff("ID" => "gssvG1"), gff("ID" => "gssvG2"))

      expect(emitted.map { |row| row[3] }).to eq(%w[gssvG1 gssvG2])
    end
  end

  describe "frequency" do
    it "is stored as a fraction, because every sibling catalog is" do
      expect(rows(gff("Frequency" => "61.194%")).first[5]).to eq(0.61194)
    end

    it "is nil when the source does not state one" do
      expect(rows(gff("Frequency" => "")).first[5]).to be_nil
    end

    # DGV's own arithmetic, on two of 37,852 real records. Reporting 1.0 would
    # be inventing a number the source does not give.
    it "is left above 1.0 rather than clamped when the source says so" do
      expect(rows(gff("Frequency" => "106.452%")).first[5]).to eq(1.06452)
    end
  end

  describe "type" do
    it "normalises the source vocabulary to a copy-number direction" do
      expect(rows(gff("variant_sub_type" => "Gain")).first[4]).to eq("gain")
      expect(rows(gff("variant_sub_type" => "Loss")).first[4]).to eq("loss")
    end

    # Matching a deletion against an ALU insertion on position alone is the
    # easiest way to produce a confident wrong answer.
    it "drops anything that is not a copy-number change" do
      %w[insertion inversion complex alu\ insertion].each do |subtype|
        expect(rows(gff("variant_sub_type" => subtype))).to be_empty
      end
    end
  end

  describe "contigs" do
    it "keeps the chr-prefixed label the other catalogs use" do
      expect(rows(gff).first.first).to eq("chr1")
    end

    # An unplaced scaffold has no business in an overlap catalog, and guessing a
    # contig is worse than dropping the record.
    it "drops a record on an unrecognised contig" do
      line = gff.sub(/\Achr1\t/, "chrUn_KI270302v1\t")

      expect(rows(line).first&.first).to be_nil
    end
  end

  it "ignores comment lines and short records" do
    expect(rows("##gff-version 3", "chr1\tCNV\tregion", gff).length).to eq(1)
  end

  # What the task does when a source is not on this host.
  #
  # It used to abort on the first one missing, which was wrong in exactly the
  # situation the task exists for: the sources are not one dataset, they live on
  # different hosts in different amounts, and the first absent took the other two
  # down with it — including clinvar_sv, which fetches its own source and needs
  # nothing local. StructuralSource already treats a partial catalog set as usable
  # and names what is absent; the builder had no business being stricter than the
  # reader.
  #
  # None of this touches bgzip: every path below returns before anything is
  # written, which is the point — these are the decisions, not the writing.
  describe "a source this host does not have" do
    around do |example|
      Dir.mktmpdir do |dir|
        @root = dir
        example.run
      end
    end

    before { allow(support).to receive(:catalog_root).and_return(@root) }

    # Every call goes through this, and the `not_to raise_error` is the assertion
    # that matters rather than boilerplate around it.
    #
    # `abort` raises SystemExit, and RSpec deliberately does not rescue that — it
    # is on the list with Interrupt and SignalException. So a test that simply
    # calls a build! that aborts does not fail: it terminates the runner partway
    # through, and the summary reads "14 examples, 0 failures", which looks
    # exactly like a pass. Only the raise_error matcher catches it, because that
    # one rescues Exception.
    def build(name, source)
      status = nil
      expect do
        @output = capture_stdout { status = support.build!(name: name, source: source) { |_io| } }
      end.not_to raise_error, "build! exited the process instead of returning"
      status
    end

    def capture_stdout
      original = $stdout
      $stdout = StringIO.new
      yield
      $stdout.string
    ensure
      $stdout = original
    end

    it "skips that catalog instead of failing the task" do
      status = build("dgv_gold", File.join(@root, "absent.gff3"))

      expect(status).to eq(:missing)
      expect(@output).to match(/dgv_gold.*SKIPPED/)
    end

    it "leaves the catalogs after it free to build" do
      # The bug as a caller observes it: one missing source used to end the run,
      # so nothing downstream of it was attempted — including clinvar_sv, which
      # needs no local source at all.
      first = build("dgv_gold", File.join(@root, "absent.gff3"))
      second = build("later", File.join(@root, "also_absent.txt"))

      expect([ first, second ]).to eq([ :missing, :missing ])
    end

    it "reports what was skipped, and why that is survivable" do
      expect { support.report!("dgv_gold" => :missing, "refgene_genes" => :built) }
        .to output(/skipped for want of a source: dgv_gold.*partial set is usable/m).to_stdout
    end

    # Silent success would leave a host looking configured when no CNV field can
    # ever be answered on it.
    it "fails when nothing at all could be built or was already there" do
      expect { support.report!("dgv_gold" => :missing, "clinvar_sv" => :missing) }
        .to raise_error(SystemExit).and output(/skipped for want of a source/).to_stdout
    end

    it "does not fail when something was already up to date" do
      expect { support.report!("dgv_gold" => :missing, "refgene_genes" => :current) }
        .not_to raise_error
    end
  end

  describe "choosing what to build" do
    it "builds everything by default" do
      expect(support.requested?("dgv_gold")).to be(true)
    end

    it "honours CATALOGS" do
      ENV["CATALOGS"] = "refgene_genes"

      expect(support.requested?("refgene_genes")).to be(true)
      expect(support.requested?("dgv_gold")).to be(false)
    ensure
      ENV.delete("CATALOGS")
    end
  end

  # nstd102 was passed as `support.fetch_nstd102!`, evaluated as an argument, so
  # the 5 MB download happened before build! had checked whether the output
  # already existed or whether the catalog had been asked for at all.
  describe "a source that has to be fetched" do
    around do |example|
      Dir.mktmpdir do |dir|
        @root = dir
        example.run
      end
    end

    before { allow(support).to receive(:catalog_root).and_return(@root) }

    it "is not resolved for a catalog that was not requested" do
      ENV["CATALOGS"] = "something_else"
      fetched = false

      support.build!(name: "clinvar_sv", source: -> { fetched = true }) { |_io| }

      expect(fetched).to be(false)
    ensure
      ENV.delete("CATALOGS")
    end

    it "is not resolved for a catalog that is already built" do
      FileUtils.mkdir_p(File.join(@root, "structural"))
      FileUtils.touch(File.join(@root, "structural", "clinvar_sv.bed.bgz"))
      fetched = false

      status = nil
      expect { status = support.build!(name: "clinvar_sv", source: -> { fetched = true }) { |_io| } }
        .to output(/up to date/).to_stdout

      expect(status).to eq(:current)
      expect(fetched).to be(false)
    end

    # A host with no outbound access skips one catalog; it does not fail the build.
    it "skips the catalog when the fetch cannot happen" do
      status = nil
      expect { status = support.build!(name: "clinvar_sv", source: -> { nil }) { |_io| } }
        .to output(/could not be fetched/).to_stdout

      expect(status).to eq(:missing)
    end
  end

  # dbVar nstd102, standing in for DECIPHER: the affected-individual side, where
  # a match is evidence of pathogenicity rather than of benignity. Getting the
  # direction or the classification wrong here inverts the conclusion.
  describe "clinvar_sv" do
    def vcf(info_overrides = {}, pos: "10001")
      info = {
        "DBVARID" => "nssv1", "SVTYPE" => "DEL", "END" => "20000",
        "SVLEN" => "-9999", "CLNSIG" => %("Pathogenic"),
        "CLNACC" => "RCV001260116.1,VCV000980940.1",
        "clinical_source" => %("ClinVar"),
        "DESC" => "GRCh37%2Fhg19%201p36.33%20AND%20not%20provided"
      }.merge(info_overrides)
      [ "1", pos, "nssv1", "T", "<DEL>", ".", ".",
       info.map { |k, v| v == true ? k : "#{k}=#{v}" }.join(";") ].join("\t")
    end

    def sv_rows(*lines)
      collected = []
      support.clinvar_sv_rows(StringIO.new(lines.join("\n") + "\n")) { |row| collected << row }
      collected
    end

    it "spans POS to END and carries the clinical assertion" do
      contig, start_pos, end_pos, id, kind, frequency, payload = sv_rows(vcf).first

      expect([ contig, start_pos, end_pos ]).to eq([ "chr1", 10_000, 20_000 ])
      expect([ id, kind ]).to eq([ "nssv1", "loss" ])
      expect(payload["clnsig"]).to eq("Pathogenic")
      expect(payload["clnacc"]).to eq("RCV001260116.1,VCV000980940.1")
      # These are laboratory submissions, not a cohort — claiming a frequency
      # would invent one.
      expect(frequency).to be_nil
    end

    # dbVar percent-encodes and quotes INFO values, so an undecoded payload
    # stores %22Uncertain%20significance%22 and no filter will ever match it.
    it "decodes the percent-encoding dbVar applies to INFO values" do
      payload = sv_rows(vcf({ "CLNSIG" => %("Uncertain%20significance") })).first.last

      expect(payload["clnsig"]).to eq("Uncertain significance")
      expect(payload["desc"]).to eq("GRCh37/hg19 1p36.33 AND not provided")
    end

    it "maps SVTYPE to a copy-number direction" do
      expect(sv_rows(vcf({ "SVTYPE" => "DEL" })).first[4]).to eq("loss")
      expect(sv_rows(vcf({ "SVTYPE" => "DUP" })).first[4]).to eq("gain")
      expect(sv_rows(vcf({ "SVTYPE" => "CNV" })).first[4]).to eq("both")
    end

    # A deletion must never match a breakend on position alone.
    it "drops anything that is not a copy-number change" do
      %w[INS INV BND].each { |type| expect(sv_rows(vcf({ "SVTYPE" => type }))).to be_empty }
    end

    it "drops a record with no END to bound it" do
      expect(sv_rows(vcf)).not_to be_empty
      expect(sv_rows(vcf.sub(/;END=\d+/, ""))).to be_empty
    end

    # 91.4% of nstd102 is IMPRECISE — mostly array CGH calls whose breakpoints
    # lie somewhere in a probe gap. Reciprocal overlap measured against those
    # bounds is a confident number resting on an approximate one, so the flag has
    # to survive into the payload rather than being parsed away.
    #
    # It arrives as a bare key with no `=`, which a split on "=" discards.
    it "records that the boundaries are approximate" do
      line = vcf.sub("SVTYPE=DEL", "IMPRECISE;CIPOS=.,0;CIEND=0,.;SVTYPE=DEL")
      payload = sv_rows(line).first.last

      expect(payload["imprecise"]).to be(true)
      expect(payload["cipos"]).to eq(".,0")
      expect(payload["ciend"]).to eq("0,.")
    end

    it "says nothing about precision when the source does not" do
      expect(sv_rows(vcf).first.last).not_to have_key("imprecise")
    end

    it "adds the chr prefix dbVar omits" do
      expect(sv_rows(vcf).first.first).to eq("chr1")
    end
  end
end

# E7's two context catalogs. Both answer "what does this span cover" for a CNV,
# which is why they live beside the copy-number catalogs rather than in their own
# machinery — but neither is a copy-number call, and the parsing is where that
# distinction is either kept or lost.
RSpec.describe "annotations:build_structural — regulatory and conserved context" do
  before(:all) do
    Rails.application.load_tasks unless defined?(@tasks_loaded) && @tasks_loaded
    @tasks_loaded = true
  end

  let(:support) { StructuralCatalogTaskSupport }

  def collect(method, *lines)
    rows = []
    support.public_send(method, StringIO.new(lines.join("\n") + "\n")) { |row| rows << row }
    rows
  end

  describe "ENCODE cCREs" do
    # A real line from encodeCcreCombined, converted from UCSC's bigBed.
    def ccre(label: "pELS,CTCF-bound", classification: "pELS")
      [ "chr1", "181251", "181601", "EH38E1310153", "488", ".", "181251", "181601",
        "255,167,0", label, classification, "4.88403259983", "enhP", "E1310153",
        "EH38E1310153 proximal enhancer-like signature" ].join("\t")
    end

    # A CNV removing a promoter and one removing a distal enhancer are different
    # findings. Collapsing both to "regulatory" would lose exactly the distinction
    # the catalog is for.
    it "keeps the element's own classification as the kind" do
      row = collect(:encode_ccre_rows, ccre(classification: "PLS")).first

      expect(row[0]).to eq("chr1")
      expect(row[1..2]).to eq([ 181_251, 181_601 ])
      expect(row[3]).to eq("EH38E1310153")
      expect(row[4]).to eq("PLS")
    end

    # CTCF binding rides inside the label rather than having its own column, and
    # it is the difference between an insulator and a plain enhancer.
    it "reads CTCF binding out of the label" do
      bound = collect(:encode_ccre_rows, ccre(label: "pELS,CTCF-bound")).first
      unbound = collect(:encode_ccre_rows, ccre(label: "dELS")).first

      expect(bound.last["ctcf_bound"]).to be(true)
      expect(unbound.last["ctcf_bound"]).to be(false)
    end

    it "carries the z-score and the human description" do
      payload = collect(:encode_ccre_rows, ccre).first.last

      expect(payload["z_score"]).to be_within(0.001).of(4.884)
      expect(payload["description"]).to include("proximal enhancer-like")
    end

    it "ignores a truncated line rather than emitting a half-interval" do
      expect(collect(:encode_ccre_rows, "chr1\t100\t200")).to be_empty
    end
  end

  describe "phastCons elements" do
    # UCSC's table dump: bin, chrom, start, end, lod=N, score.
    def element(lod: "lod=48", score: "377")
      [ "585", "chr1", "12007", "12020", lod, score ].join("\t")
    end

    it "reads the interval and the conservation score" do
      row = collect(:phastcons_rows, element).first

      expect(row[0]).to eq("chr1")
      expect(row[1..2]).to eq([ 12_007, 12_020 ])
      expect(row[4]).to eq("conserved_element")
      expect(row.last).to eq({ "lod" => 48, "score" => 377 })
    end

    # Ten million elements share a name column that says nothing, so the id has to
    # be built from the locus or every row would collide.
    it "gives each element an id derived from its locus" do
      rows = collect(:phastcons_rows, element, [ "585", "chr1", "9999", "10010", "lod=12", "200" ].join("\t"))

      expect(rows.map { |r| r[3] }.uniq.size).to eq(2)
      expect(rows.first[3]).to include("chr1", "12007")
    end

    it "survives a name column with no lod at all" do
      row = collect(:phastcons_rows, element(lod: ".")).first

      expect(row.last).to eq({ "score" => 377 })
    end
  end

  # Opt-in for opposite reasons: cCREs are 927k intervals and only matter for a
  # non-coding span; phastCons is 10.4 M and would slow every CNV lookup.
  it "registers both as optional rather than default catalogs" do
    optional = File.read(Rails.root.join("bioservice/variants/catalogs.py"))
                   [ /STRUCTURAL_OPTIONAL = \((.*?)\)/m, 1 ]

    expect(optional).to include("encode_ccre", "phastcons_elements")
  end
end
