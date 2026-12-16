require "rails_helper"

# The genome map behind the results page. CGView draws one circle for the whole
# genome, so every variant has to arrive as a single absolute coordinate and the
# colour has to mean the same thing it means in the table below.
#
# Paths mirror the legacy /api/uploads/:job_id/variants/* set on purpose:
# VariantFetcher builds them by name, and serving them from the canonical run is
# what lets the proven renderer draw Postgres-backed data unchanged.
RSpec.describe "Api::AnalysisRuns map", type: :request do
  let(:job) { Job.create!(job_type: :vcf_file, status: :completed, claim_digest: claim_as!) }
  let(:run) do
    AnalysisRun.create!(
      job: job, assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
      annotation_provider: AnalysisRun::PROVIDER_NATIVE,
      study_design: AnalysisRun::SINGLETON, available_fields: %w[qual]
    )
  end

  # chr1 and chr2 lengths, so absolute offsets are real rather than invented.
  before do
    GenomeCoordinateMap.reset!
    { "NC_000001.11" => 248_956_422, "NC_000002.12" => 242_193_529 }.each do |accession, length|
      Chromosome.create!(chr_accession: accession, sequence_length: length,
                         genome_accession: Grch38Contigs::ASSEMBLY_ACCESSION)
    end
  end

  after { GenomeCoordinateMap.reset! }

  def plant(accession:, pos:, end_pos: nil, klass: Allele::SNV, ordinal: 1, payload: {},
            ref: "A", alt: "G")
    allele = Allele.create!(
      assembly_accession: run.assembly_accession, chromosome_accession: accession,
      chrom_label: Grch38Contigs::ACCESSION_TO_LABEL[accession], pos: pos,
      end_pos: end_pos || pos, ref: ref, alt: alt, variant_class: klass,
      allele_hash: Allele.canonical_hash(assembly_accession: run.assembly_accession,
        chromosome_accession: accession, pos: pos, ref: ref, alt: alt)
    )
    RunVariant.create!(analysis_run: run, allele: allele, first_pass_ordinal: ordinal)
    unless payload.empty?
      AlleleAnnotation.create!(allele: allele, analysis_run: run,
        source_key: AlleleAnnotation::NATIVE_SOURCE,
        match_method: AlleleAnnotation::MATCH_INGEST, payload: payload)
    end
    allele
  end

  def body = JSON.parse(response.body)

  describe "the manifest" do
    it "carries the offsets that turn a contig position into an absolute one" do
      get "/api/analysis_runs/#{run.id}/map/manifest"

      expect(response).to have_http_status(:ok)
      expect(body["contig_abs_start"]["chr1"]).to eq(1)
      expect(body["contig_abs_start"]["chr2"]).to eq(248_956_423)
      expect(body["genome_abs_length"]).to eq(248_956_422 + 242_193_529)
      expect(body["contigs"].first).to eq({ "name" => "chr1", "length" => 248_956_422 })
    end

    # Alphabetical order would put chr10 before chr2 and draw the genome wrong,
    # while every position would still map back consistently — a bug that looks
    # like a rendering quirk rather than a coordinate error.
    it "orders contigs by the assembly, not by name" do
      Chromosome.create!(chr_accession: "NC_000010.11", sequence_length: 133_797_422,
                         genome_accession: Grch38Contigs::ASSEMBLY_ACCESSION)
      GenomeCoordinateMap.reset!

      get "/api/analysis_runs/#{run.id}/map/manifest"

      expect(body["contigs"].map { |c| c["name"] }).to eq(%w[chr1 chr2 chr10])
    end

    # The strip under the map draws the same bands as the reference genome's
    # overview, so it reads them from the same collected file.
    it "carries the assembly's cytobands when they were collected, and nil otherwise" do
      Dir.mktmpdir do |dir|
        allow(ENV).to receive(:[]).and_call_original
        allow(ENV).to receive(:[]).with("DATA_DIR").and_return(dir)

        get "/api/analysis_runs/#{run.id}/map/manifest"
        expect(body).to have_key("karyotype")
        expect(body["karyotype"]).to be_nil

        ReferenceKaryotype.new.write(assembly: run.assembly_accession, database: "hg38",
          chromosomes: { "NC_000001.11" => { name: "1", length: 248_956_422,
                                             bands: [ [ 1, 2_300_000, "p36.33", "gneg" ] ] } })
        get "/api/analysis_runs/#{run.id}/map/manifest"

        expect(body.dig("karyotype", "database")).to eq("hg38")
        expect(body.dig("karyotype", "chromosomes", "NC_000001.11", "bands"))
          .to eq([ [ 1, 2_300_000, "p36.33", "gneg" ] ])
        expect(body["contig_accessions"]["chr1"]).to eq("NC_000001.11")
      end
    end

    it "is not readable without authorization" do
      other = Job.create!(job_type: :vcf_file, status: :completed, claim_digest: "someone-else")
      hidden = AnalysisRun.create!(job: other, assembly_accession: run.assembly_accession,
        annotation_provider: AnalysisRun::PROVIDER_NATIVE, study_design: AnalysisRun::SINGLETON)

      get "/api/analysis_runs/#{hidden.id}/map/manifest"

      expect(response).to have_http_status(:not_found)
    end
  end

  describe "the glyphs" do
    before do
      plant(accession: "NC_000001.11", pos: 1_000,
            payload: { "acmg_classification" => "likely_pathogenic" })
      plant(accession: "NC_000002.12", pos: 5_000, end_pos: 5_236, klass: Allele::DEL,
            ref: "N", alt: "<DEL>",
            payload: { "cnv_kind" => "loss", "cnv_classification" => "uncertain_significance" })
      plant(accession: "NC_000001.11", pos: 9_000, ordinal: nil)   # never surfaced
    end

    it "places every variant on one absolute axis" do
      get "/api/analysis_runs/#{run.id}/map/variants/default"

      expect(body["count"]).to eq(2)
      expect(body["columns"]["abs_pos"]).to contain_exactly(1_000, 248_956_422 + 5_000)
    end

    # A deletion is an interval. VariantOverlay hit-tests against both ends, so a
    # CNV drawn as a point would be unclickable across most of its span.
    it "carries the end coordinate, so a CNV is a range rather than a point" do
      get "/api/analysis_runs/#{run.id}/map/variants/default"

      row = body["columns"]["abs_pos"].each_index.find { |i| body["columns"]["type"][i] == 2 }
      expect(body["columns"]["abs_end"][row] - body["columns"]["abs_pos"][row]).to eq(236)
    end

    # The colour has to mean what the badge in the table means, and each allele
    # belongs to exactly one framework: ACMG declines copy-number calls, ClinGen
    # scores them.
    it "colours by whichever framework classified the allele" do
      get "/api/analysis_runs/#{run.id}/map/variants/default"

      expect(body["columns"]["suggested_classification"])
        .to contain_exactly("likely_pathogenic", "uncertain_significance")
    end

    it "follows the table's scope toggle" do
      get "/api/analysis_runs/#{run.id}/map/variants/default", params: { scope: "all" }

      expect(body["count"]).to eq(3)
    end

    # Absolute bounds are a genome-wide interval that can span contigs, so they
    # have to be resolved back into per-contig ranges rather than compared to a
    # position directly.
    it "restricts a range request to the window, across a contig boundary" do
      get "/api/analysis_runs/#{run.id}/map/variants/range",
          params: { absStart: 248_956_000, absEnd: 248_970_000, scope: "all" }

      expect(body["columns"]["abs_pos"]).to eq([ 248_956_422 + 5_000 ])
    end

    # A hover names the gene, the consequence and the inheritance before a click,
    # from the same fields as the table's columns.
    it "carries the gene, consequence and inheritance a hover shows" do
      allele = plant(accession: "NC_000001.11", pos: 12_000, payload: {
        "acmg_classification" => "pathogenic", "gene_symbol" => "KCNQ2", "effect" => "missense_variant"
      })
      RunVariant.find_by(allele: allele).update!(inheritance: "de_novo")

      get "/api/analysis_runs/#{run.id}/map/variants/default"

      columns = body["columns"]
      at = columns["id"].index(allele.id)
      expect([ columns["gene"][at], columns["effect"][at], columns["inheritance"][at] ])
        .to eq([ "KCNQ2", "missense_variant", "de_novo" ])
      cnv = columns["type"].index(2)
      expect(columns["effect"][cnv]).to eq("copy number")
    end

    # A copy-number call can span hundreds of genes; a hover names a few.
    it "cuts a long gene list to the first few and counts the rest" do
      plant(accession: "NC_000002.12", pos: 90_000, end_pos: 990_000, klass: Allele::DEL,
            ref: "N", alt: "<DEL>", payload: {
              "cnv_kind" => "loss", "cnv_gene_count" => 5,
              "cnv_gene_symbols" => "A1, B2, C3, D4, E5", "cnv_classification" => "pathogenic"
            })

      get "/api/analysis_runs/#{run.id}/map/variants/default"

      at = body["columns"]["suggested_classification"].index("pathogenic")
      expect(body["columns"]["gene"][at]).to eq("A1, B2, C3 +2 more")
      expect(body["columns"]["effect"][at]).to eq("5 genes")
    end

    it "is columnar rather than an array of objects" do
      get "/api/analysis_runs/#{run.id}/map/variants/default"

      expect(body["columns"].keys)
        .to include("abs_pos", "abs_end", "type", "id", "suggested_classification")
      expect(body["columns"]["abs_pos"]).to be_an(Array)
    end
  end

  # A spanning deletion is a placeholder for a deletion recorded elsewhere.
  # Drawing it as one more deletion shows the same event twice.
  it "does not draw a spanning deletion as a deletion" do
    plant(accession: "NC_000001.11", pos: 2_000, klass: Allele::SPANNING, ref: "ACGT", alt: "*")

    get "/api/analysis_runs/#{run.id}/map/variants/default"

    expect(body["columns"]["type"]).to eq([ 7 ])
  end

  describe "density" do
    it "counts variants into fixed bins across the genome" do
      plant(accession: "NC_000001.11", pos: 1_000)
      plant(accession: "NC_000001.11", pos: 1_100)
      plant(accession: "NC_000002.12", pos: 400_000)

      get "/api/analysis_runs/#{run.id}/map/variants/density"

      expect(body["bin_size"]).to be > 0
      expect(body["bins"].sum { |b| b["count"] }).to eq(3)
      expect(body["max"]).to eq(2)
    end
  end

  describe "details" do
    it "resolves a clicked absolute position back to its allele" do
      allele = plant(accession: "NC_000001.11", pos: 7_000,
                     payload: { "acmg_classification" => "pathogenic" })

      get "/api/analysis_runs/#{run.id}/map/variants/details", params: { positions: "7000" }

      expect(body["variants"].first["id"]).to eq(allele.id)
      expect(body["variants"].first["suggested"]).to eq("pathogenic")
    end

    it "answers empty for a position nothing sits on" do
      get "/api/analysis_runs/#{run.id}/map/variants/details", params: { positions: "999999" }

      expect(body["variants"]).to eq([])
    end
  end

  # The two DISTINCTs behind types_present/chromosomes_present were 8.9s of a
  # 9.1s manifest on a 5.3M-variant run, paid again on every page load for facts
  # that cannot change once the run is done. The test env uses :null_store, so
  # the cache is swapped in here rather than asserted around.
  describe "manifest facets" do
    around do |example|
      previous = Rails.cache
      Rails.cache = ActiveSupport::Cache::MemoryStore.new
      example.run
    ensure
      Rails.cache = previous
    end

    def distinct_queries
      seen = 0
      subscriber = ActiveSupport::Notifications.subscribe("sql.active_record") do |*, payload|
        seen += 1 if payload[:sql]&.include?("DISTINCT")
      end
      yield
      seen
    ensure
      ActiveSupport::Notifications.unsubscribe(subscriber)
    end

    it "computes the facets once for a completed run" do
      plant(accession: "NC_000001.11", pos: 1_000)

      first = distinct_queries { get "/api/analysis_runs/#{run.id}/map/candidates/manifest" }
      expect(response).to have_http_status(:ok)
      expect(first).to be > 0

      second = distinct_queries { get "/api/analysis_runs/#{run.id}/map/candidates/manifest" }
      expect(response).to have_http_status(:ok)
      expect(second).to eq(0)
      expect(body.dig("filters", "types_present")).to eq([ Allele::SNV ])
    end

    it "does not cache a run whose job is still running" do
      plant(accession: "NC_000001.11", pos: 1_000)
      get "/api/analysis_runs/#{run.id}/map/candidates/manifest"
      job.update!(status: :running)

      repeat = distinct_queries { get "/api/analysis_runs/#{run.id}/map/candidates/manifest" }
      expect(response).to have_http_status(:ok)
      expect(repeat).to be > 0
    end
  end

  # The gene track answers "which genes did this run actually hit", not "which
  # genes exist" — GRCh38 has 39,018 and a reader looking at candidates wants the
  # ~1,800 with something in them.
  describe "the affected gene track" do
    # Gene belongs_to :genome, so every fixture below hangs off one reference.
    let(:genome) { Genome.create!(accession_number: Grch38Contigs::ASSEMBLY_ACCESSION) }

    def gene(symbol, accession:, start:, stop:, strand: "plus")
      Gene.create!(symbol: symbol, genome: genome, chromosome_accession: accession,
                   genome_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
                   start: start, stop: stop, orientation: strand, gene_type: "PROTEIN_CODING")
    end

    it "returns only genes a variant in the scope lands in" do
      hit = plant(accession: "NC_000001.11", pos: 5_000, payload: { "gene_symbol" => "HITGENE" })
      plant(accession: "NC_000001.11", pos: 6_000, ordinal: nil,
            payload: { "gene_symbol" => "UNSURFACED" })
      gene("HITGENE", accession: "NC_000001.11", start: 4_000, stop: 7_000, strand: "minus")
      gene("UNSURFACED", accession: "NC_000001.11", start: 5_500, stop: 8_000, strand: "plus")
      gene("UNTOUCHED", accession: "NC_000001.11", start: 900_000, stop: 950_000, strand: "plus")
      expect(hit).to be_present

      get "/api/analysis_runs/#{run.id}/map/candidates/variants/genes"

      expect(response).to have_http_status(:ok)
      symbols = body["genes"].map { |g| g["symbol"] }
      expect(symbols).to eq([ "HITGENE" ])
      expect(body["genes"].first).to include(
        "chrom" => "chr1", "start" => 4_000, "stop" => 7_000,
        "strand" => -1, "biotype" => "PROTEIN_CODING"
      )
    end

    it "picks up the genes a copy-number call lists instead of gene_symbol" do
      plant(accession: "NC_000002.12", pos: 3_000, end_pos: 40_000, klass: Allele::DEL,
            payload: { "cnv_gene_symbols" => "CNVA;CNVB" })
      %w[CNVA CNVB].each_with_index do |symbol, i|
        gene(symbol, accession: "NC_000002.12", start: 3_000 + i, stop: 20_000)
      end

      get "/api/analysis_runs/#{run.id}/map/candidates/variants/genes"

      expect(response).to have_http_status(:ok)
      expect(body["genes"].map { |g| g["symbol"] }.sort).to eq(%w[CNVA CNVB])
    end

    it "widens to every variant under the all scope" do
      plant(accession: "NC_000001.11", pos: 6_000, ordinal: nil,
            payload: { "gene_symbol" => "UNSURFACED" })
      gene("UNSURFACED", accession: "NC_000001.11", start: 5_500, stop: 8_000, strand: "plus")

      get "/api/analysis_runs/#{run.id}/map/all/variants/genes"

      expect(response).to have_http_status(:ok)
      expect(body["genes"].map { |g| g["symbol"] }).to eq([ "UNSURFACED" ])
    end
  end

  # One filter set drives the table and the map. If they can disagree, a reader
  # narrows the list and studies a picture of a different population.
  describe "classification filtering" do
    before do
      plant(accession: "NC_000001.11", pos: 1_100, payload: { "acmg_classification" => "pathogenic" })
      plant(accession: "NC_000001.11", pos: 1_200, payload: { "acmg_classification" => "benign" })
      plant(accession: "NC_000001.11", pos: 1_300, payload: { "acmg_classification" => "likely_benign" })
      plant(accession: "NC_000001.11", pos: 1_400,
            payload: { "acmg_classification" => "uncertain_significance" })
      plant(accession: "NC_000001.11", pos: 1_500)                          # nothing classified it
      # ClinVar only, and in the combined form ClinVar actually writes.
      plant(accession: "NC_000001.11", pos: 1_600, payload: { "clinvar_clnsig" => "Benign/Likely_benign" })
    end

    def map_count(query = "")
      get "/api/analysis_runs/#{run.id}/map/candidates/variants/default#{query}"
      body["count"]
    end

    def table_count(query = "")
      get "/api/analysis_runs/#{run.id}/variants?scope=candidates#{query}"
      body["total"]
    end

    it "hides benign and likely benign by default, and keeps the unclassified" do
      expect(map_count).to eq(3)     # pathogenic, VUS, unclassified
      expect(table_count).to eq(3)
    end

    it "shows everything when every class is asked for" do
      expect(map_count("?classes=all")).to eq(6)
      expect(table_count("&classes=all")).to eq(6)
    end

    it "narrows the map and the table to exactly the same set" do
      %w[pathogenic uncertain_significance benign unclassified all].each do |choice|
        expect(map_count("?classes=#{choice}")).to eq(table_count("&classes=#{choice}")),
          "map and table disagree for classes=#{choice}"
      end
    end

    it "reads ClinVar where our own suggester reached nothing" do
      # "Benign/Likely_benign" carries both words; likely_benign wins, as the
      # more specific of the two.
      expect(map_count("?classes=likely_benign")).to eq(2)
      expect(map_count("?classes=benign")).to eq(1)
    end

    it "never hides an unclassified variant with the benign ones" do
      expect(map_count("?classes=unclassified")).to eq(1)
      get "/api/analysis_runs/#{run.id}/map/candidates/manifest"
      expect(body.dig("classifications", "hidden_by_default")).to eq(%w[benign likely_benign])
    end

    it "reports legend counts for what is hidden, not only for what is shown" do
      get "/api/analysis_runs/#{run.id}/map/candidates/manifest"

      counts = body.dig("classifications", "counts")
      expect(counts).to include(
        "pathogenic" => 1, "uncertain_significance" => 1,
        "benign" => 1, "likely_benign" => 2, "unclassified" => 1
      )
      # Present at zero rather than absent, so the control can say "none here".
      expect(counts).to include("likely_pathogenic" => 0)
    end

    it "keeps the gene track to genes the visible variants land in" do
      genome = Genome.create!(accession_number: Grch38Contigs::ASSEMBLY_ACCESSION)
      plant(accession: "NC_000002.12", pos: 2_000,
            payload: { "acmg_classification" => "benign", "gene_symbol" => "BENIGNONLY" })
      Gene.create!(symbol: "BENIGNONLY", genome: genome, chromosome_accession: "NC_000002.12",
                   genome_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
                   start: 1_000, stop: 3_000, orientation: "plus", gene_type: "PROTEIN_CODING")

      get "/api/analysis_runs/#{run.id}/map/candidates/variants/genes"
      expect(body["genes"].map { |g| g["symbol"] }).not_to include("BENIGNONLY")

      get "/api/analysis_runs/#{run.id}/map/candidates/variants/genes?classes=all"
      expect(body["genes"].map { |g| g["symbol"] }).to include("BENIGNONLY")
    end
  end

  # A map click can land on a variant thirty pages away. The panel still has to
  # fill, so the page asks for that one row by allele.
  describe "fetching one variant by allele" do
    it "returns the row whatever page or filter the table is on" do
      # Neighbours, so "one row came back" cannot pass by there being only one.
      5.times { |i| plant(accession: "NC_000002.12", pos: 5_000 + i * 100) }
      benign = plant(accession: "NC_000002.12", pos: 7_000,
                     payload: { "acmg_classification" => "benign", "gene_symbol" => "OFFPAGE" })
      5.times { |i| plant(accession: "NC_000002.12", pos: 9_000 + i * 100) }

      get "/api/analysis_runs/#{run.id}/variants",
          params: { allele_ids: benign.id, scope: "all", classes: "all", per_page: 50 }

      expect(response).to have_http_status(:ok)
      expect(body["total"]).to eq(1)
      row = body["variants"].first
      expect(row["allele_id"]).to eq(benign.id)
      expect(row["chrom"]).to eq("chr2")
      # The panel renders from `annotation`; an id with no evidence attached
      # would open an empty panel, which is the bug this replaces.
      expect(row.dig("annotation", "gene_symbol")).to eq("OFFPAGE")
    end

    it "ignores rubbish in the list rather than erroring" do
      plant(accession: "NC_000001.11", pos: 3_000)

      get "/api/analysis_runs/#{run.id}/variants", params: { allele_ids: "not-an-id,,99999999" }

      expect(response).to have_http_status(:ok)
      expect(body["total"]).to eq(0)
    end
  end

  # fetchVariantDetails reads result.variants; this endpoint alone answered
  # `details`, so the detail panel resolved to null every time it opened.
  describe "the map's own detail lookup" do
    it "keys its rows the way every other endpoint does" do
      allele = plant(accession: "NC_000001.11", pos: 4_242,
                     payload: { "acmg_classification" => "pathogenic" })
      abs = GenomeCoordinateMap.for(run.assembly_accession).absolute("NC_000001.11", 4_242)

      get "/api/analysis_runs/#{run.id}/map/candidates/variants/details", params: { positions: abs }

      expect(response).to have_http_status(:ok)
      expect(body).to have_key("variants")
      expect(body["variants"].map { |v| v["id"] }).to eq([ allele.id ])
    end
  end

  # The reference trio's seven "pathogenic" candidates were all
  # Conflicting_classifications_of_pathogenicity, filed as pathogenic by a bare
  # substring test — the legend offered them as the run's only findings.
  describe "ClinVar's compound classifications" do
    it "never reads conflicting as a pathogenic finding" do
      plant(accession: "NC_000001.11", pos: 8_100,
            payload: { "clinvar_clnsig" => "Conflicting_classifications_of_pathogenicity" })
      plant(accession: "NC_000001.11", pos: 8_200, payload: { "clinvar_clnsig" => "Pathogenic" })

      get "/api/analysis_runs/#{run.id}/map/candidates/manifest"
      counts = body.dig("classifications", "counts")

      expect(counts["conflicting"]).to eq(1)
      expect(counts["pathogenic"]).to eq(1)
    end

    it "files the other ClinVar-only assertions under themselves, not unclassified" do
      {
        "drug_response" => "drug_response",
        "risk" => "Likely_risk_allele",
        "protective" => "protective",
      }.each_with_index do |(bucket, clnsig), i|
        plant(accession: "NC_000002.12", pos: 4_000 + i * 100,
              payload: { "clinvar_clnsig" => clnsig })
        expect(VariantClassificationFilter::ALL).to include(bucket)
      end

      get "/api/analysis_runs/#{run.id}/map/candidates/manifest"
      counts = body.dig("classifications", "counts")

      expect(counts.slice("drug_response", "risk", "protective"))
        .to eq("drug_response" => 1, "risk" => 1, "protective" => 1)
      expect(counts["unclassified"]).to eq(0)
    end
  end

  # A cached derived value has to be keyed on the derivation as well as the data.
  describe "tally caching across a change of rules" do
    around do |example|
      previous = Rails.cache
      Rails.cache = ActiveSupport::Cache::MemoryStore.new
      example.run
    ensure
      Rails.cache = previous
    end

    it "does not serve a tally computed under different bucketing rules" do
      plant(accession: "NC_000001.11", pos: 8_100,
            payload: { "clinvar_clnsig" => "Conflicting_classifications_of_pathogenicity" })

      get "/api/analysis_runs/#{run.id}/map/candidates/manifest"
      expect(body.dig("classifications", "counts", "conflicting")).to eq(1)

      # Stand in for a deploy that changes how variants are bucketed: the run is
      # untouched, so only the logic version can retire the cached answer.
      stub_const("VariantClassificationFilter::LOGIC_VERSION", "deadbeefcafe")
      allow(VariantClassificationFilter).to receive(:tally)
        .and_return(VariantClassificationFilter::ALL.index_with { 99 })

      get "/api/analysis_runs/#{run.id}/map/candidates/manifest"
      expect(body.dig("classifications", "counts", "conflicting")).to eq(99)
    end
  end
end
