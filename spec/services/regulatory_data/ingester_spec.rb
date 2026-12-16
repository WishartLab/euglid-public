require "rails_helper"
require "tmpdir"
require "fileutils"

RSpec.describe RegulatoryData::Ingester do
  let(:genome) { create(:genome) }
  let!(:tf)        { create(:gene, genome: genome, symbol: "HSF1", locus_tag: "YGL073W", gene_id: 1) }
  let!(:target_a)  { create(:gene, genome: genome, symbol: "SSA1", locus_tag: "YAL005C", gene_id: 2) }
  let!(:target_b)  { create(:gene, genome: genome, symbol: "MISS", locus_tag: "YNL999W", gene_id: 3) }

  # Fake adapter built from an in-memory array so we don't need fixture TSVs here.
  # Constants inside an anonymous Class.new(...) block bind to the enclosing
  # scope (the spec file), not the anonymous class — so we override the
  # source_db reader instead of declaring SOURCE_DB.
  let(:stub_adapter) do
    Class.new(RegulatoryData::BaseAdapter) do
      attr_writer :records

      def source_db
        "trrust"
      end

      def each_record
        return enum_for(:each_record) unless block_given?

        @records.each { |r| yield r }
      end
    end
  end

  def record(attrs)
    RegulatoryData::BaseAdapter::Record.new(
      source_symbol:    attrs[:source_symbol],
      target_symbol:    attrs[:target_symbol],
      source_ncbi_id:   attrs[:source_ncbi_id],
      target_ncbi_id:   attrs[:target_ncbi_id],
      source_locus:     attrs[:source_locus],
      target_locus:     attrs[:target_locus],
      interaction_type: attrs[:interaction_type] || "activates",
      confidence:       attrs[:confidence] || "high",
      evidence:         "stub",
      pubmed_ids:       attrs[:pubmed_ids] || [ "1" ],
      source_db:        "trrust",
      source_record_id: attrs[:source_record_id]
    )
  end

  it "resolves both endpoints and inserts an edge" do
    adapter = stub_adapter.new(tsv_paths: [])
    adapter.records = [
      record(source_symbol: "HSF1", target_symbol: "SSA1", source_record_id: "r1")
    ]

    stats = described_class.new(genome: genome, adapters: [ adapter ]).run!

    expect(stats.inserted).to eq(1)
    expect(GeneInteraction.count).to eq(1)
    edge = GeneInteraction.first
    expect(edge.source_gene).to eq(tf)
    expect(edge.target_gene).to eq(target_a)
  end

  it "matches by NCBI gene_id when provided, regardless of symbol" do
    adapter = stub_adapter.new(tsv_paths: [])
    adapter.records = [
      record(source_ncbi_id: 1, target_ncbi_id: 2, source_record_id: "r1")
    ]

    described_class.new(genome: genome, adapters: [ adapter ]).run!
    expect(GeneInteraction.first.source_gene).to eq(tf)
  end

  it "falls back to locus_tag when symbol misses (yeast case)" do
    adapter = stub_adapter.new(tsv_paths: [])
    adapter.records = [
      record(source_symbol: "YGL073W", target_symbol: "YAL005C", source_record_id: "r1")
    ]

    described_class.new(genome: genome, adapters: [ adapter ]).run!
    expect(GeneInteraction.first.source_gene).to eq(tf)
  end

  it "skips records whose endpoints don't exist in this genome" do
    adapter = stub_adapter.new(tsv_paths: [])
    adapter.records = [
      record(source_symbol: "UNKNOWN", target_symbol: "SSA1", source_record_id: "r1"),
      record(source_symbol: "HSF1",    target_symbol: "ALSO_MISSING", source_record_id: "r2")
    ]

    stats = described_class.new(genome: genome, adapters: [ adapter ]).run!
    expect(stats.unresolved_source).to eq(1)
    expect(stats.unresolved_target).to eq(1)
    expect(GeneInteraction.count).to eq(0)
  end

  it "skips low-confidence records by default" do
    adapter = stub_adapter.new(tsv_paths: [])
    adapter.records = [
      record(source_symbol: "HSF1", target_symbol: "SSA1", source_record_id: "low", confidence: "low")
    ]

    stats = described_class.new(genome: genome, adapters: [ adapter ]).run!
    expect(stats.low_confidence).to eq(1)
    expect(GeneInteraction.count).to eq(0)
  end

  it "merges multiple adapter rows for the same TF→target into a single edge" do
    adapter = stub_adapter.new(tsv_paths: [])
    adapter.records = [
      record(source_symbol: "HSF1", target_symbol: "SSA1",
             source_record_id: "rA", pubmed_ids: [ "111" ],
             confidence: "medium", interaction_type: "binds"),
      record(source_symbol: "HSF1", target_symbol: "SSA1",
             source_record_id: "rB", pubmed_ids: [ "222", "333" ],
             confidence: "high", interaction_type: "activates")
    ]

    described_class.new(genome: genome, adapters: [ adapter ]).run!

    expect(GeneInteraction.count).to eq(1)
    edge = GeneInteraction.first
    expect(edge.pubmed_ids).to match_array(%w[111 222 333])
    expect(edge.confidence).to eq("high")        # highest wins
    expect(edge.interaction_type).to eq("binds") # conflicting/unknown modes retain unspecified effect
  end

  it "is idempotent: re-running the same input does not duplicate rows" do
    adapter = stub_adapter.new(tsv_paths: [])
    adapter.records = [
      record(source_symbol: "HSF1", target_symbol: "SSA1", source_record_id: "r1")
    ]

    described_class.new(genome: genome, adapters: [ adapter ]).run!
    expect { described_class.new(genome: genome, adapters: [ adapter ]).run! }
      .not_to change(GeneInteraction, :count)
  end

  it "skips self-loops" do
    adapter = stub_adapter.new(tsv_paths: [])
    adapter.records = [
      record(source_symbol: "HSF1", target_symbol: "HSF1", source_record_id: "self")
    ]

    stats = described_class.new(genome: genome, adapters: [ adapter ]).run!
    expect(stats.self_loops).to eq(1)
    expect(GeneInteraction.count).to eq(0)
  end

  it "touches the genome to invalidate the API cache" do
    adapter = stub_adapter.new(tsv_paths: [])
    adapter.records = [
      record(source_symbol: "HSF1", target_symbol: "SSA1", source_record_id: "r1")
    ]

    before = genome.updated_at
    travel(1.second) do
      described_class.new(genome: genome, adapters: [ adapter ]).run!
    end
    expect(genome.reload.updated_at).to be > before
  end

  # Default-adapter path: source files are picked by NCBI taxid so a genome
  # never ingests another organism's regulatory data.
  describe "organism gating" do
    around do |example|
      Dir.mktmpdir do |dir|
        @sources = Pathname.new(dir)
        %w[tflink tflink_ls trrust yeastract collectri go].each { |sub| FileUtils.mkdir_p(@sources.join(sub)) }
        example.run
      end
    end

    it "ingests only source files matching the genome's organism taxid" do
      genome.update!(organism_id: 559292) # S. cerevisiae S288C

      # Human file present but must be ignored for a yeast genome.
      File.write(@sources.join("tflink/human.tsv"),
                 "Name.TF\tName.Target\tPubmedID\nTP53\tCDKN1A\t111;222\n")
      # Yeast file should be ingested (HSF1 -> SSA1 resolves to fixture genes).
      File.write(@sources.join("tflink/yeast.tsv"),
                 "Name.TF\tName.Target\tPubmedID\nHSF1\tSSA1\t111;222\n")

      stats = described_class.new(genome: genome, sources_dir: @sources).run!

      expect(stats.organism_matched).to be(true)
      expect(stats.source_keys).to eq([ "yeast" ])
      expect(GeneInteraction.count).to eq(1)
      edge = GeneInteraction.first
      expect(edge.source_gene).to eq(tf)
      expect(edge.target_gene).to eq(target_a)
    end

    it "reads YEASTRACT+'s gzipped flat file for yeast, keeping its binding-only pairs as the low tier" do
      genome.update!(organism_id: 559292)
      flat = File.read(Rails.root.join("spec/fixtures/regulatory/yeastract_flat_sample.tsv"))
      Zlib::GzipWriter.open(@sources.join("yeastract/yeast.tsv.gz").to_s) { |gz| gz.write(flat) }
      File.write(@sources.join("yeastract/yeast.tsv.gz.source"), "Yeastract-Regulations-Saccharomyces_cerevisiae_S288c-2026-10-28.tsv.gz\n")

      described_class.new(genome: genome, sources_dir: @sources).run!

      expect(GeneInteraction.where(source_db: "yeastract").map { |e| [ e.target_gene.symbol, e.confidence ] }).to contain_exactly([ "SSA1", "high" ], [ "MISS", "low" ])
    end

    it "reads CollecTRI's file for the genome's species only" do
      header = File.readlines(Rails.root.join("spec/fixtures/regulatory/collectri_human_sample.tsv")).first
      row = "P1\tP2\tHSF1\tSSA1\tTrue\tTrue\tFalse\tTrue\tTrue\tFalse\tCollecTRI\tCollecTRI:1;CollecTRI:2\t" \
            "{\"CollecTRI_sign_decision\": \"PMID\"}\t%s\t%s\n"
      File.write(@sources.join("collectri/human.tsv"), header + format(row, 9606, 9606))
      File.write(@sources.join("collectri/rat.tsv"), header + format(row.sub("HSF1\tSSA1", "HSF1\tMISS"), 10116, 10116))

      genome.update!(organism_id: 10116) # rat: only the orthology file
      described_class.new(genome: genome, sources_dir: @sources).run!

      expect(GeneInteraction.sole).to have_attributes(source_db: "collectri_ortholog", confidence: "inferred",
                                                      interaction_type: "activates", target_gene: target_b)
    end

    it "reads GO's gzipped GAF for the species and resolves genes named by UniProtKB" do
      tf.update!(uniprot_accession: "P32583")
      target_a.update!(uniprot_accession: "P10591")
      line = [ "UniProtKB", "P32583", "HSF1", "enables", "GO:0001228", "PMID:1|PMID:2", "IDA", "", "F", "", "",
               "protein", "taxon:559292", "20240101", "SGD", "has_input(UniProtKB:P10591)", "" ].join("\t")
      Zlib::GzipWriter.open(@sources.join("go/yeast.gaf.gz").to_s) { |gz| gz.write("!gaf-version: 2.2\n#{line}\n") }
      genome.update!(organism_id: 559292)

      described_class.new(genome: genome, sources_dir: @sources).run!

      expect(GeneInteraction.sole).to have_attributes(source_db: "go", source_gene: tf, target_gene: target_a,
                                                      interaction_type: "activates", confidence: "high")
    end

    it "reads GTRD's per-factor directory for Arabidopsis and keeps its binding as the low tier" do
      FileUtils.mkdir_p(@sources.join("gtrd/arabidopsis"))
      File.write(@sources.join("gtrd/arabidopsis/P32583.txt"), "ID\tGene symbol\tSiteCount\nYAL005C\tX\t2\n")
      tf.update!(uniprot_accession: "P32583")
      genome.update!(organism_id: 559292)
      expect(described_class.new(genome: genome, sources_dir: @sources).run!.per_source).to be_empty

      genome.update!(organism_id: 3702) # Arabidopsis
      described_class.new(genome: genome, sources_dir: @sources).run!
      expect(GeneInteraction.sole).to have_attributes(source_db: "gtrd", confidence: "low", source_gene: tf, target_gene: target_a)
    end

    it "reads GTRD's fission yeast files, whose PomBase IDs NCBI's locus tags carry after SPOM_" do
      FileUtils.mkdir_p(@sources.join("gtrd/pombe"))
      File.write(@sources.join("gtrd/pombe/P32583.txt"), "ID\tGene symbol\tSiteCount\nSPAC3A11.12c\trpt5\t1\n")
      tf.update!(uniprot_accession: "P32583")
      target_a.update!(locus_tag: "SPOM_SPAC3A11.12C")
      genome.update!(organism_id: 4896) # fission yeast

      stats = described_class.new(genome: genome, sources_dir: @sources).run!
      expect(stats.source_keys).to eq([ "pombe" ])
      expect(GeneInteraction.sole).to have_attributes(source_db: "gtrd", source_gene: tf, target_gene: target_a)
    end

    it "matches yeastract files to yeast regardless of filename" do
      genome.update!(organism_id: 559292)
      File.write(@sources.join("yeastract/RegulationTwoColumnTable_Documented_x.tsv"),
                 "YGL073W\tHSF1\tYAL005C\tSSA1\tpositive\t111;222\n")

      stats = described_class.new(genome: genome, sources_dir: @sources).run!

      expect(stats.organism_matched).to be(true)
      expect(GeneInteraction.count).to eq(1)
    end

    it "ingests the computed pea links by GeneID onto the inferred tier, and only for pea" do
      FileUtils.mkdir_p(@sources.join("pea_atlas"))
      File.write(@sources.join("pea_atlas/pea.tsv"),
                 "tf_gene_id\ttarget_gene_id\ttf_v1a\ttarget_v1a\ttf_family\tmutual_rank\tmutual_rank_centred\tpearson_r\tpearson_r_centred\n" \
                 "1\t2\tPsat1g000010\tPsat2g000020\tMYB\t1.0\t2.0\t0.9\t0.85\n")

      genome.update!(organism_id: 559292)
      expect(described_class.new(genome: genome, sources_dir: @sources).run!.per_source).not_to have_key("pea_atlas")

      genome.update!(organism_id: 3888) # garden pea
      stats = described_class.new(genome: genome, sources_dir: @sources).run!

      expect(stats.source_keys).to eq([ "pea" ])
      edge = GeneInteraction.sole
      expect([ edge.source_gene, edge.target_gene ]).to eq([ tf, target_a ])
      expect(edge).to have_attributes(source_db: "pea_atlas", confidence: "inferred", interaction_type: "binds",
                                      pubmed_ids: [], source_record_id: "Psat1g000010|Psat2g000020")
      expect(edge.evidence).to include("mutual rank 1.0 (2.0 with each study centred)", "MYB factor")
    end

    it "keeps TFLink large-scale binding as low-tier rows beside the curated ones, for the matching species only" do
      header = "Name.TF\tName.Target\tPubmedID\tSource.database\tSmall-scale.evidence\n"
      File.write(@sources.join("tflink_ls/zebrafish.tsv"), header +
                 "HSF1\tMISS\t27924024\tGTRD\tNo\n" \
                 "HSF1\tSSA1\t27924024\tGTRD\tYes\n")
      File.write(@sources.join("tflink/zebrafish.tsv"), "Name.TF\tName.Target\tPubmedID\nHSF1\tSSA1\t111;222\n")

      genome.update!(organism_id: 559292)
      expect(described_class.new(genome: genome, sources_dir: @sources).run!.per_source).to be_empty

      genome.update!(organism_id: 7955) # zebrafish
      stats = described_class.new(genome: genome, sources_dir: @sources).run!

      expect(stats.source_keys).to eq([ "zebrafish" ])
      expect(stats.low_confidence).to eq(0)
      rows = GeneInteraction.order(:source_db).map { |e| [ e.source_db, e.target_gene.symbol, e.confidence ] }
      expect(rows).to eq([ %w[tflink SSA1 high], %w[tflink_ls MISS low] ])
    end

    it "ingests nothing and reports organism_matched=false when no source matches" do
      genome.update!(organism_id: 999_999) # not in the catalog
      File.write(@sources.join("tflink/human.tsv"),
                 "Name.TF\tName.Target\tPubmedID\nTP53\tCDKN1A\t111;222\n")

      stats = described_class.new(genome: genome, sources_dir: @sources).run!

      expect(stats.organism_matched).to be(false)
      expect(stats.inserted).to eq(0)
      expect(GeneInteraction.count).to eq(0)
    end
  end
  it "prefers a valid locus to legacy duplicates with missing coordinates" do
    duplicate = create(:gene, genome: genome, gene_id: tf.gene_id, symbol: tf.symbol, start: nil, stop: nil)
    adapter = stub_adapter.new(tsv_paths: [])
    adapter.records = [ record(source_ncbi_id: tf.gene_id, target_ncbi_id: target_a.gene_id, source_record_id: "valid") ]
    described_class.new(genome: genome, adapters: [ adapter ]).run!
    expect(GeneInteraction.first.source_gene_id).to eq(tf.id)
    expect(GeneInteraction.first.source_gene_id).not_to eq(duplicate.id)
  end

  it "skips ambiguous loci and does not remap an unresolved supplied Gene ID by symbol" do
    create(:gene, genome: genome, gene_id: tf.gene_id, symbol: tf.symbol, start: 2000, stop: 3000)
    adapter = stub_adapter.new(tsv_paths: [])
    adapter.records = [ record(source_ncbi_id: tf.gene_id, source_symbol: tf.symbol, target_ncbi_id: target_a.gene_id, source_record_id: "ambiguous") ]
    expect(described_class.new(genome: genome, adapters: [ adapter ]).run!.unresolved_source).to eq(1)
    expect(GeneInteraction.count).to eq(0)
  end

  context "validated replacement" do
    around do |example|
      Dir.mktmpdir do |dir|
        @replacement_sources = Pathname.new(dir)
        FileUtils.mkdir_p(@replacement_sources.join("trrust"))
        genome.update!(organism_id: 9606)
        example.run
      end
    end

    def replacement
      described_class.new(genome: genome, sources_dir: @replacement_sources, replace: true)
    end

    it "backs up previous rows and replaces stale records using only matching organism files" do
      stale = create(:gene_interaction, genome: genome, source_gene: tf, target_gene: target_b, source_db: "trrust")
      File.write(@replacement_sources.join("trrust/human.tsv"), "HSF1\tSSA1\tActivation\t111\n")
      File.write(@replacement_sources.join("trrust/mouse.tsv"), "HSF1\tMISS\tRepression\t222\n")
      stats = replacement.run!
      expect(GeneInteraction.pluck(:target_gene_id)).to eq([ target_a.id ])
      backup = File.readlines(stats.backup_path).map { |line| JSON.parse(line) }
      expect(backup.first["id"]).to eq(stale.id)
    ensure
      FileUtils.rm_f(stats.backup_path) if stats&.backup_path
    end

    it "keeps previous records when a source is empty or unresolvable" do
      stale = create(:gene_interaction, genome: genome, source_gene: tf, target_gene: target_b, source_db: "trrust")
      File.write(@replacement_sources.join("trrust/human.tsv"), "UNKNOWN\tMISSING\tActivation\t111\n")
      expect { replacement.run! }.to raise_error(/empty or missing/)
      expect(GeneInteraction.find(stale.id)).to eq(stale)
    end

    it "keeps previous records when an imported source is missing" do
      stale = create(:gene_interaction, genome: genome, source_gene: tf, target_gene: target_b, source_db: "tflink")
      File.write(@replacement_sources.join("trrust/human.tsv"), "HSF1\tSSA1\tActivation\t111\n")
      expect { replacement.run! }.to raise_error(/empty or missing/)
      expect(GeneInteraction.find(stale.id)).to eq(stale)
    end

    it "rolls back a failed publication" do
      stale = create(:gene_interaction, genome: genome, source_gene: tf, target_gene: target_b, source_db: "trrust")
      File.write(@replacement_sources.join("trrust/human.tsv"), "HSF1\tSSA1\tActivation\t111\n")
      allow(GeneInteraction).to receive(:upsert_all).and_raise("write failed")
      expect { replacement.run! }.to raise_error("write failed")
      expect(GeneInteraction.find(stale.id)).to eq(stale)
    end
  end
end
