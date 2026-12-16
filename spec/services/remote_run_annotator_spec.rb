require "rails_helper"

# Two facts the annotation seam assigns to Rails, both of which failed silently in
# production before they were pinned here.
RSpec.describe RemoteRunAnnotator do
  let(:job) { Job.create!(job_type: :vcf_file, status: :running) }
  let(:run) do
    AnalysisRun.create!(
      job: job, assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
      annotation_provider: AnalysisRun::PROVIDER_NATIVE, study_design: AnalysisRun::SINGLETON
    )
  end

  # Records every batch it is handed, and answers with nothing.
  class RecordingClient
    attr_reader :batches
    def initialize(sources = {}) = (@batches = []; @sources = sources)
    def annotate(loci:, **)
      @batches << loci
      { "results" => [], "sources" => @sources }
    end
  end

  # Answers each locus with its own position, slowly enough that requests overlap,
  # and records how many were outstanding at once.
  class OverlappingClient
    SOURCES = { "gnomad_exomes" => { "status" => "ok", "fields" => %w[gnomad_exome_all],
                                     "processed" => 1, "matched" => 1, "seconds" => 0.1,
                                     "catalog" => "all 24 contigs" } }.freeze
    attr_reader :started, :most_at_once

    def initialize(fail_on: nil)
      @lock = Mutex.new
      @started = []
      @open = 0
      @most_at_once = 0
      @fail_on = fail_on
    end

    def annotate(loci:, **)
      @lock.synchronize do
        @started << loci.first[:pos]
        @open += 1
        @most_at_once = [ @most_at_once, @open ].max
      end
      sleep 0.05
      raise PythonAnnotationClient::Error, "annotation service failed: batch at #{loci.first[:pos]}" if
        loci.first[:pos] == @fail_on
      { "results" => loci.map { |l| { "key" => l[:key], "annotations" => { "gnomad_exome_all" => l[:pos] } } },
        "sources" => SOURCES }
    ensure
      @lock.synchronize { @open -= 1 }
    end
  end

  def allele!(chrom_accession, chrom_label, pos, end_pos: nil, variant_class: Allele::SNV,
              ref: "A", alt: "G")
    allele = Allele.create!(
      assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
      chromosome_accession: chrom_accession, chrom_label: chrom_label,
      pos: pos, end_pos: end_pos || pos, ref: ref, alt: alt, variant_class: variant_class,
      allele_hash: Allele.canonical_hash(
        assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
        chromosome_accession: chrom_accession, pos: pos, ref: ref, alt: alt
      ), created_at: Time.current
    )
    RunVariant.create!(analysis_run_id: run.id, allele_id: allele.id)
    allele
  end

  describe "batch ordering" do
    # Not a preference. Every file-backed catalog is a position-sorted BGZF read
    # through tabix, so an ordered batch is one forward pass per contig while a
    # batch in allele_id order is thousands of random seeks. This regressed once
    # already: find_in_batches silently discards a custom order and iterates by
    # primary key — it prints a warning and carries on.
    it "walks each contig in ascending position, whatever order the rows were inserted" do
      # Inserted deliberately scrambled, and interleaved across two contigs, so
      # allele_id order is neither position order nor contig-grouped.
      [ [ "NC_000002.12", "chr2", 500 ], [ "NC_000001.11", "chr1", 900 ],
        [ "NC_000002.12", "chr2", 100 ], [ "NC_000001.11", "chr1", 100 ],
        [ "NC_000001.11", "chr1", 500 ], [ "NC_000002.12", "chr2", 900 ] ].each do |acc, label, pos|
        allele!(acc, label, pos)
      end

      # One request at a time, so the order requests arrive in is the walk order.
      # With several in flight they can arrive in either order; what each batch
      # holds is the same.
      client = RecordingClient.new
      described_class.new(run, client: client, batch_size: 10, in_flight: 1).annotate!

      seen = client.batches.map { |b| b.map { |l| [ l[:chrom], l[:pos] ] } }

      # One batch per contig, each ascending, contigs not interleaved.
      expect(seen).to eq([
        [ [ "chr1", 100 ], [ "chr1", 500 ], [ "chr1", 900 ] ],
        [ [ "chr2", 100 ], [ "chr2", 500 ], [ "chr2", 900 ] ]
      ])
    end

    it "does not split a contig across batches out of order" do
      [ 300, 100, 400, 200 ].each { |pos| allele!("NC_000001.11", "chr1", pos) }

      client = RecordingClient.new
      described_class.new(run, client: client, batch_size: 2, in_flight: 1).annotate!

      expect(client.batches.map { |b| b.map { |l| l[:pos] } }).to eq([ [ 100, 200 ], [ 300, 400 ] ])
    end
  end

  # A batch is about 35 s on the pipeline host and 20 s of writing here; asked one
  # at a time, each side idled while the other worked.
  describe "requests in flight" do
    before { (1..6).each { |i| allele!("NC_000001.11", "chr1", i * 100) } }

    # What the run reads: its own rows over its base snapshot (RunPayloads), which
    # in reference mode is where every answer goes.
    def annotations
      by_id = RunPayloads.fetch(run.reload, run.run_variants.pluck(:allele_id))
      Allele.where(id: by_id.keys).pluck(:id, :pos).to_h { |id, pos| [ pos, by_id[id]["gnomad_exome_all"] ] }
    end

    it "answers the first batch alone, then keeps the limit outstanding" do
      # The first answer names the catalogs the cache is keyed on; nothing can be
      # served from or stored in it before then.
      client = OverlappingClient.new
      described_class.new(run, client: client, batch_size: 1, in_flight: 3).annotate!

      expect(client.started).to start_with(100)
      expect(client.started).to contain_exactly(100, 200, 300, 400, 500, 600)
      expect(client.most_at_once).to eq(3)
    end

    it "writes every answer as asking one at a time would" do
      receipt = described_class.new(run, client: OverlappingClient.new, batch_size: 1, in_flight: 3).annotate!

      expect(annotations).to eq((1..6).to_h { |i| [ i * 100, i * 100 ] })
      expect(receipt).to include("alleles_processed" => 6, "alleles_matched" => 6, "in_flight" => 3)
      expect(receipt["sources"]["gnomad_exomes"]["batches"]).to eq(6)
      expect(receipt["seconds"].keys).to contain_exactly("total", "waiting_on_service", "writing")
    end

    it "fails the run on a batch that fails, writing nothing asked after it" do
      client = OverlappingClient.new(fail_on: 300)
      annotator = described_class.new(run, client: client, batch_size: 1, in_flight: 2)

      expect { annotator.annotate! }.to raise_error(PythonAnnotationClient::Error, /batch at 300/)
      expect(annotations.keys).to contain_exactly(100, 200)
    end

    it "stops before the next batch when told to, writing nothing it did not ask" do
      client = OverlappingClient.new
      asked = 0
      stop = -> { (asked += 1) > 2 }
      annotator = described_class.new(run, client: client, batch_size: 1, in_flight: 1, stop: stop)

      expect { annotator.annotate! }.to raise_error(RemoteRunAnnotator::Stopped, /chr1:300/)
      expect(client.started).to eq([ 100, 200 ])
      expect(annotations.keys).to contain_exactly(100, 200)
    end

    it "sends which loci the predictors are asked about, and records it" do
      asked = []
      client = Object.new
      client.define_singleton_method(:annotate) do |loci:, predictors: nil, **|
        asked << predictors
        { "results" => [], "sources" => OverlappingClient::SOURCES }
      end

      receipt = described_class.new(run, client: client, batch_size: 3, predictors: "rare").annotate!
      expect(asked.uniq).to eq([ "rare" ])
      expect(receipt["predictors"]).to eq("rare")

      expect(described_class.new(run, client: RecordingClient.new).annotate!["predictors"]).to eq("all")
    end

    it "stays one at a time when the first answer gives nothing to key the cache on" do
      client = RecordingClient.new
      receipt = described_class.new(run, client: client, batch_size: 1, in_flight: 3).annotate!

      expect(client.batches.map { |b| b.first[:pos] }).to eq([ 100, 200, 300, 400, 500, 600 ])
      expect(receipt["in_flight"]).to eq(3)
    end
  end

  # The copy-number source matches a region, not an allele, and the only thing it
  # has to work from is what this class puts on the wire. A locus that arrives
  # without its span is not an error there — it is read as "not a copy-number
  # query" and silently produces no CNV annotation at all.
  describe "the span on the wire" do
    it "sends the modelled end and class alongside the position" do
      allele!("NC_000001.11", "chr1", 1_000_001, end_pos: 1_100_000,
              variant_class: Allele::DEL, ref: "N", alt: "<DEL>")

      client = RecordingClient.new
      described_class.new(run, client: client).annotate!

      expect(client.batches.first.first).to include(
        pos: 1_000_001, end_pos: 1_100_000, variant_class: "DEL"
      )
    end

    it "sends them for a plain SNV too, because what counts as a CNV is not this class's call" do
      # The ingester classes both a 3 bp sequence deletion and a 2 Mb <DEL> as
      # DEL; only the span separates them, and the threshold for "large enough to
      # be in an SV catalog" belongs with the catalogs.
      allele!("NC_000001.11", "chr1", 100)

      client = RecordingClient.new
      described_class.new(run, client: client).annotate!

      expect(client.batches.first.first).to include(end_pos: 100, variant_class: "SNV")
    end
  end

  describe "the receipt" do
    let(:ok_source) do
      { "gnomad_exomes" => { "status" => "ok", "fields" => %w[gnomad_exome_all],
                             "processed" => 1, "matched" => 0, "seconds" => 0.5,
                             "catalog" => "all 24 contigs" } }
    end
    let(:other_source) do
      { "dbnsfp" => { "status" => "ok", "fields" => %w[revel_score],
                      "processed" => 1, "matched" => 0, "seconds" => 0.25,
                      "catalog" => "dbNSFP5.4a" } }
    end

    before { allele!("NC_000001.11", "chr1", 100) }

    def annotate_with(sources)
      receipt = described_class.new(run, client: RecordingClient.new(sources)).annotate!
      versions = run.reload.tool_versions.deep_dup
      versions["_annotate"] = receipt
      run.update!(tool_versions: versions)
      receipt
    end

    it "keeps sources an earlier partial run recorded" do
      # SOURCES=dbnsfp left tool_versions claiming dbNSFP was the only source ever
      # applied, while millions of gnomAD and ANNOVAR annotations sat in
      # allele_annotations unaccounted for. The receipt is the run's provenance,
      # not one invocation's log.
      annotate_with(ok_source)
      receipt = annotate_with(other_source)

      expect(receipt["sources"].keys).to contain_exactly("gnomad_exomes", "dbnsfp")
      expect(receipt["sources_last_run"]).to eq([ "dbnsfp" ])
    end

    it "sums each source's wall time across batches" do
      allele!("NC_000001.11", "chr1", 200)
      receipt = described_class.new(run, client: RecordingClient.new(ok_source),
                                         batch_size: 1).annotate!

      expect(receipt["sources"]["gnomad_exomes"]["batches"]).to eq(2)
      expect(receipt["sources"]["gnomad_exomes"]["seconds"]).to eq(1.0)
    end

    it "does not revoke fields a previous run supplied" do
      # Deriving unavailable_fields from this invocation alone would mark gnomAD's
      # fields unavailable purely because this run did not ask for them, sending
      # the cascade back to NOT EVALUATED over data already on the run.
      annotate_with(ok_source)
      receipt = annotate_with(other_source)

      expect(receipt["unavailable_fields"]).to be_empty
      expect(run.reload.available_fields).to include("gnomad_exome_all", "revel_score")
    end

    it "records how a source decided a match, which is no longer uniform" do
      # "This variant is in gnomAD" and "something 50% like it is in gnomAD" are
      # not the same claim, and the receipt is what a reader has to tell them
      # apart.
      overlap = { "structural" => { "status" => "ok", "fields" => %w[cnv_population_frequency],
                                    "processed" => 1, "matched" => 1, "seconds" => 0.1,
                                    "catalog" => "all 8 catalogs",
                                    "match_method" => AlleleAnnotation::MATCH_RECIPROCAL_OVERLAP } }
      receipt = described_class.new(run, client: RecordingClient.new(overlap)).annotate!

      expect(receipt["sources"]["structural"]["match_method"])
        .to eq(AlleleAnnotation::MATCH_RECIPROCAL_OVERLAP)
    end

    it "keeps a setting the source declared that this method has never heard of" do
      # ANNOVAR's splicing window decides which variants are typed splicing at all,
      # so two runs annotated at different windows are not carrying the same field.
      # The merge used to enumerate the keys it knew, which is exactly why nothing
      # could record that — and a receipt whose whole job is reproducibility has to
      # carry a setting it was not written to expect.
      configured = { "consequence" => { "status" => "ok", "fields" => %w[typeseq],
                                        "processed" => 1, "matched" => 1, "seconds" => 0.1,
                                        "catalog" => "ANNOVAR hg38_refGeneWithVer",
                                        "splicing_threshold" => 15,
                                        "exonic_splicing" => true } }
      receipt = described_class.new(run, client: RecordingClient.new(configured)).annotate!

      expect(receipt["sources"]["consequence"]).to include("splicing_threshold" => 15,
                                                           "exonic_splicing" => true)
    end

    it "reports a source that could not run, with its fields, so they read as unevaluated" do
      broken = { "dbnsfp" => { "status" => "unavailable", "fields" => %w[revel_score],
                               "reason" => "no projected dbNSFP catalog found" } }
      receipt = described_class.new(run, client: RecordingClient.new(broken)).annotate!

      expect(receipt["status"]).to eq("partial")
      expect(receipt["unavailable_fields"]).to eq([ "revel_score" ])
      expect(run.reload.available_fields).not_to include("revel_score")
    end
  end
  # A new run's catalog fields are stored once, in the shared cache, and the run
  # reads them from there (RunPayloads); a whole-genome trio used to copy 7.2
  # million of them onto itself.
  describe "an allele a source stopped matching" do
    # Answers only the loci at `matched`, with the source's status as given.
    class SelectiveClient
      def initialize(matched:, status: "ok") = (@matched = matched; @status = status)

      def annotate(loci:, **)
        { "results" => loci.select { |l| @matched.include?(l[:pos]) }
                           .map { |l| { "key" => l[:key], "annotations" => { "in_giab_difficult" => true } } },
          "sources" => { "genomic_context" => { "status" => @status, "fields" => %w[in_giab_difficult in_repeat_masker],
                                                "processed" => loci.size, "matched" => 0, "seconds" => 0.1,
                                                "catalog" => "all 4 tracks" } } }
      end
    end

    let!(:dropped) { allele!("NC_000001.11", "chr1", 100) }
    let!(:still) { allele!("NC_000001.11", "chr1", 200) }

    def own(allele) = AlleleAnnotation.find_by!(analysis_run_id: run.id, allele_id: allele.id).payload

    before do
      [ dropped, still ].each do |allele|
        AlleleAnnotation.create!(allele_id: allele.id, analysis_run: run, source_key: AlleleAnnotation::NATIVE_SOURCE,
                                 payload: { "in_giab_difficult" => true, "acmg_classification" => "benign" })
      end
    end

    it "takes that source's fields off its row and leaves the rest" do
      described_class.new(run, client: SelectiveClient.new(matched: [ 200 ]), sources: %w[genomic_context]).annotate!

      expect(own(dropped)).to eq("acmg_classification" => "benign")
      expect(own(still)).to eq("in_giab_difficult" => true, "acmg_classification" => "benign")
    end

    it "keeps them when the source could not run" do
      described_class.new(run, client: SelectiveClient.new(matched: [], status: "failed"),
                               sources: %w[genomic_context]).annotate!

      expect(own(dropped)).to include("in_giab_difficult" => true)
    end
  end

  describe "reference mode" do
    before { (1..4).each { |i| allele!("NC_000001.11", "chr1", i * 100) } }

    # Answers like OverlappingClient, except at `degraded_at`, where gnomAD reports
    # it could not run: the same sources answering differently, so a different
    # fingerprint.
    class DegradingClient < OverlappingClient
      def initialize(degraded_at:) = (super(); @degraded_at = degraded_at)

      def annotate(loci:, **)
        answer = super
        return answer unless loci.first[:pos] == @degraded_at

        { "results" => [ { "key" => loci.first[:key], "annotations" => { "gnomad_exome_all" => -1 } } ],
          "sources" => { "gnomad_exomes" => SOURCES["gnomad_exomes"].merge("catalog" => "1 of 24 contigs") } }
      end
    end

    def own_rows(of = run) = AlleleAnnotation.where(analysis_run_id: of.id, source_key: AlleleAnnotation::NATIVE_SOURCE)
    def read(of = run) = RunPayloads.fetch(of.reload, of.run_variants.pluck(:allele_id)).transform_values { |p| p["gnomad_exome_all"] }
    def annotate(of = run, client: OverlappingClient.new, **options)
      described_class.new(of, client: client, batch_size: 1, in_flight: 1, **options).annotate!
    end

    it "stores a new run's answers in the cache only, and records that snapshot as its base" do
      receipt = annotate

      snapshot = run.reload.tool_versions.dig("_annotation_base", "snapshot")
      expect(snapshot).to be_present.and eq(receipt.dig("cache", "snapshot"))
      expect(receipt.dig("cache", "referenced")).to be(true)
      expect(own_rows).to be_empty
      expect(AlleleAnnotation.where(analysis_run_id: nil, catalog_snapshot: snapshot).count).to eq(4)
      expect(read.values).to contain_exactly(100, 200, 300, 400)
    end

    it "serves a second run from the cache without writing anything for it" do
      annotate
      second = AnalysisRun.create!(job: Job.create!(job_type: :vcf_file, status: :running),
                                   assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
                                   annotation_provider: AnalysisRun::PROVIDER_NATIVE,
                                   study_design: AnalysisRun::SINGLETON)
      run.run_variants.each { |rv| RunVariant.create!(analysis_run_id: second.id, allele_id: rv.allele_id) }
      client = OverlappingClient.new

      receipt = annotate(second, client: client)

      expect(client.started.size).to eq(1)   # only the first batch, which names the snapshot
      expect(receipt["cache"]).to include("alleles_served" => 3, "alleles_derived" => 1)
      expect(own_rows(second)).to be_empty
      expect(read(second).values).to contain_exactly(100, 200, 300, 400)
    end

    it "writes a partial annotation to the run's own rows, over the base" do
      annotate
      annotate(sources: %w[gnomad_exomes])

      expect(own_rows.count).to eq(4)
      expect(read.values).to contain_exactly(100, 200, 300, 400)
    end

    it "keeps annotating an older run, whose own rows hold full copies, the old way" do
      AlleleAnnotation.create!(allele_id: run.run_variants.first.allele_id, analysis_run: run,
                               source_key: AlleleAnnotation::NATIVE_SOURCE, payload: { "gene_symbol" => "SCN1A" })

      receipt = annotate

      expect(receipt.dig("cache", "referenced")).to be(false)
      expect(run.reload.tool_versions).not_to have_key("_annotation_base")
      expect(own_rows.count).to eq(4)
    end

    it "writes a batch whose sources answered differently to the run, and caches it nowhere" do
      annotate(client: DegradingClient.new(degraded_at: 300))

      degraded = Allele.find_by!(pos: 300)
      expect(own_rows.pluck(:allele_id)).to eq([ degraded.id ])
      expect(AlleleAnnotation.where(analysis_run_id: nil, allele_id: degraded.id)).to be_empty
      expect(read[degraded.id]).to eq(-1)
    end

    it "drops from a re-annotated run's rows the fields its base now supplies, and keeps the rest" do
      annotate
      candidate = run.run_variants.first.allele_id
      AlleleAnnotation.create!(allele_id: candidate, analysis_run: run, source_key: AlleleAnnotation::NATIVE_SOURCE,
                               payload: { "gnomad_exome_all" => 999, "acmg_classification" => "benign" })

      annotate

      expect(own_rows.find_by!(allele_id: candidate).payload).to eq("acmg_classification" => "benign")
      expect(read[candidate]).not_to eq(999)
    end
  end
end
