require "rails_helper"

# The read API over the canonical variant schema. Two things here are the point:
#   * the reproducibility receipt — every pass carries its filter set's name,
#     version and definition_hash, so a published run is checkable.
#   * "not evaluated" survives serialization. A pass the run couldn't evaluate must
#     reach the client as evaluated:false plus the missing fields, never as
#     variant_count 0 — which would read as "we looked and found nothing".
RSpec.describe "Api::AnalysisRuns", type: :request do
  let(:job) { Job.create!(job_type: :vcf_file, status: :completed, claim_digest: claim_as!) }
  let(:run) do
    AnalysisRun.create!(
      job: job, assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
      annotation_provider: AnalysisRun::PROVIDER_NATIVE,
      study_design: AnalysisRun::TRIO, joint_called: false,
      available_fields: %w[qual filter_status zygosity genotype_quality],
      records_in: 3, records_loaded: 3, records_rejected: 0
    )
  end
  let!(:proband) { run.samples.create!(name: "C1", ordinal: 0, pedigree_role: Sample::PROBAND) }
  let!(:mother)  { run.samples.create!(name: "M1", ordinal: 1, pedigree_role: Sample::MOTHER) }
  let!(:father)  { run.samples.create!(name: "F1", ordinal: 2, pedigree_role: Sample::FATHER) }

  def plant(pos:, inheritance: nil, ordinal: nil, gene: nil)
    hash = Allele.canonical_hash(assembly_accession: run.assembly_accession,
      chromosome_accession: "NC_000001.11", pos: pos, ref: "A", alt: "G")
    allele = Allele.create!(assembly_accession: run.assembly_accession,
      chromosome_accession: "NC_000001.11", chrom_label: "chr1", pos: pos, end_pos: pos,
      ref: "A", alt: "G", allele_hash: hash, variant_class: Allele::SNV)
    # Both together, as PassRunner writes them. An ordinal without a template is a
    # state the stamping cannot produce, and a fixture that invents one tests a
    # pass filter against rows no cascade could have surfaced.
    RunVariant.create!(analysis_run: run, allele: allele, filter_status: "PASS", qual: 99.0,
                       site_depth: 40, inheritance: inheritance, first_pass_ordinal: ordinal,
                       first_pass_template: (FilterTemplates::DEFAULT if ordinal))
    VariantCall.create!(analysis_run: run, sample: proband, allele: allele,
                        zygosity: VariantCall::HET, genotype: "0/1", depth: 40, genotype_quality: 60)
    VariantCall.create!(analysis_run: run, sample: mother, allele: allele,
                        zygosity: VariantCall::HOM_REF, genotype: "0/0", depth: 35, genotype_quality: 50)
    if gene
      AlleleAnnotation.create!(allele: allele, analysis_run: run, source_key: AlleleAnnotation::NATIVE_SOURCE,
        match_method: AlleleAnnotation::MATCH_INGEST, payload: { "gene_symbol" => gene })
    end
    allele
  end

  def add_pass(ordinal:, name:, variant_count: nil, new_variant_count: nil, unavailable: [])
    fs = FilterSet.create!(name: name, version: 1,
                           definition: { "field" => "qual", "op" => "gte", "value" => 50 })
    run.analysis_passes.create!(filter_set: fs, ordinal: ordinal, label: name.titleize,
                                variant_count: variant_count, new_variant_count: new_variant_count,
                                unavailable_fields: unavailable, evaluated_at: Time.current)
  end

  before do
    plant(pos: 100, inheritance: RunVariant::DE_NOVO, ordinal: 1, gene: "SCN2A")
    plant(pos: 200, inheritance: RunVariant::INHERITED, ordinal: 2)
    plant(pos: 300, inheritance: RunVariant::INHERITED)             # never surfaced
    add_pass(ordinal: 1, name: "strict", variant_count: 1, new_variant_count: 1)
    add_pass(ordinal: 2, name: "relaxed", variant_count: 2, new_variant_count: 1)
    add_pass(ordinal: 3, name: "needs_annotation", unavailable: [ "field:gnomad_exome_all" ])
  end

  def body = JSON.parse(response.body)

  describe "GET /api/analysis_runs/:id" do
    it "returns the run, its capabilities and its samples" do
      get "/api/analysis_runs/#{run.id}"

      expect(response).to have_http_status(:ok)
      expect(body["study_design"]).to eq("trio")
      expect(body["capabilities"]).to include("de_novo" => true, "inheritance" => "full")
      expect(body["samples"].map { |s| s["pedigree_role"] }).to eq(%w[proband mother father])
      expect(body["records"]).to eq("in" => 3, "loaded" => 3, "rejected" => 0)
      expect(body["counts"]).to eq("variants" => 3, "surfaced" => 2)
    end

    it "tallies only the inheritance labels actually written" do
      get "/api/analysis_runs/#{run.id}"

      expect(body["inheritance"]).to eq("de_novo" => 1, "inherited" => 2)
      # A label the run never produced is absent, not zero — "de_novo: 0" would read
      # as a negative finding rather than an unused branch.
      expect(body["inheritance"]).not_to have_key("hom_recessive")
    end

    it "carries each pass's filter set identity as the reproducibility receipt" do
      get "/api/analysis_runs/#{run.id}"

      strict = body["passes"].first
      expect(strict["filter_set"]).to include("name" => "strict", "version" => 1)
      expect(strict["filter_set"]["definition_hash"]).to match(/\A[0-9a-f]{64}\z/)
      expect(strict).to include("evaluated" => true, "variant_count" => 1, "new_variant_count" => 1)
    end

    # Two cascades can share ordinals; the page sends the template back with the
    # ordinal, so each pass has to say which cascade it belongs to.
    it "names each pass's cascade" do
      fs = FilterSet.create!(name: "cnv_rare", version: 1,
                             definition: { "field" => "qual", "op" => "gte", "value" => 50 })
      run.analysis_passes.create!(filter_set: fs, ordinal: 1, label: "Rare", template: FilterTemplates::CNV,
                                  variant_count: 0, new_variant_count: 0, unavailable_fields: [],
                                  evaluated_at: Time.current)

      get "/api/analysis_runs/#{run.id}"

      kinds = body["passes"].map { |p| [ p["template"], p["ordinal"], p["kind"] ] }
      expect(kinds).to include([ "rare_disease", 1, "sequence" ], [ "cnv", 1, "copy_number" ])
    end

    it "reports an unevaluable pass as not evaluated, not as zero matches" do
      get "/api/analysis_runs/#{run.id}"

      unevaluable = body["passes"].last
      expect(unevaluable["evaluated"]).to be(false)
      expect(unevaluable["variant_count"]).to be_nil
      expect(unevaluable["unavailable_fields"]).to eq([ "field:gnomad_exome_all" ])
    end

    it "404s for an unknown run" do
      get "/api/analysis_runs/999999"
      expect(response).to have_http_status(:not_found)
    end
  end

  # The page opens the list at a variant chosen on the map and steps from it, so
  # the place reported has to be the one the list would show it at.
  describe "GET /api/analysis_runs/:id/variants/position" do
    def allele_at(pos) = Allele.find_by!(pos: pos).id

    it "places a candidate where the list shows it, under the same filters and order" do
      [ {}, { sort: "pass" }, { sort: "position" }, { inheritance: RunVariant::INHERITED } ].each do |filters|
        get "/api/analysis_runs/#{run.id}/variants", params: filters
        listed = body["variants"].map { |v| v["allele_id"] }

        listed.each_with_index do |allele_id, index|
          get "/api/analysis_runs/#{run.id}/variants/position", params: filters.merge(allele_id: allele_id)
          expect(body).to include("allele_id" => allele_id, "position" => index + 1)
        end
      end
    end

    it "has no position for a variant the filters leave out" do
      get "/api/analysis_runs/#{run.id}/variants/position",
          params: { allele_id: allele_at(100), inheritance: RunVariant::INHERITED }
      expect(body["position"]).to be_nil

      # Ingested but never surfaced.
      get "/api/analysis_runs/#{run.id}/variants/position", params: { allele_id: allele_at(300) }
      expect(body["position"]).to be_nil
    end

    it "does not rank every ingested variant" do
      get "/api/analysis_runs/#{run.id}/variants/position",
          params: { allele_id: allele_at(300), scope: "all" }

      expect(response).to have_http_status(:ok)
      expect(body["position"]).to be_nil
    end

    it "says which order it placed the variant in" do
      get "/api/analysis_runs/#{run.id}/variants/position", params: { allele_id: allele_at(100), sort: "bogus" }
      expect(body["sort"]).to eq("evidence")
    end

    it "asks for an allele" do
      get "/api/analysis_runs/#{run.id}/variants/position"
      expect(response).to have_http_status(:bad_request)
    end
  end

  describe "GET /api/jobs/:job_id/analysis_run" do
    it "resolves the run from the job id the submitter holds" do
      get "/api/jobs/#{job.job_id}/analysis_run"

      expect(response).to have_http_status(:ok)
      expect(body["id"]).to eq(run.id)
      expect(body["job_id"]).to eq(job.job_id)
    end

    it "404s when the job has no run" do
      other = Job.create!(job_type: :vcf_file, status: :completed, claim_digest: claim_as!)
      get "/api/jobs/#{other.job_id}/analysis_run"
      expect(response).to have_http_status(:not_found)
    end
  end

  describe "GET /api/analysis_runs/:id/variants" do
    it "returns only surfaced candidates, earliest pass first" do
      get "/api/analysis_runs/#{run.id}/variants"

      expect(body["total"]).to eq(2)
      expect(body["variants"].map { |v| v["pos"] }).to eq([ 100, 200 ])
      expect(body["variants"].map { |v| v["first_pass_ordinal"] }).to eq([ 1, 2 ])
    end

    it "includes the per-sample calls and the annotated gene symbol" do
      get "/api/analysis_runs/#{run.id}/variants"

      first = body["variants"].first
      expect(first["gene_symbol"]).to eq("SCN2A")
      expect(first["inheritance"]).to eq("de_novo")
      expect(first["calls"].map { |c| c["pedigree_role"] }).to contain_exactly("proband", "mother")
      expect(first["calls"].find { |c| c["pedigree_role"] == "proband" })
        .to include("zygosity" => "het", "genotype_quality" => 60)
    end

    it "has no source position for a run that was not lifted" do
      get "/api/analysis_runs/#{run.id}/variants"

      expect(body["variants"].map { |v| v["source_position"] }).to all(be_nil)
    end

    it "gives a lifted run's variants their GRCh37 position, where the liftover kept it" do
      run.update!(tool_versions: { "_liftover" => { "source_build" => "GRCh37", "target_build" => "GRCh38" } })
      run.run_variants.joins(:allele).find_by(alleles: { pos: 100 })
         .update!(extra: { "SRC_CHROM" => "1", "SRC_POS" => 87 })

      get "/api/analysis_runs/#{run.id}/variants"

      by_pos = body["variants"].index_by { |v| v["pos"] }
      expect(by_pos[100]["source_position"]).to eq("build" => "GRCh37", "chrom" => "1", "pos" => 87)
      # Lifted before the position was kept: unknown, never the GRCh38 one.
      expect(by_pos[200]["source_position"]).to be_nil
    end

    it "narrows by inheritance label" do
      get "/api/analysis_runs/#{run.id}/variants", params: { inheritance: "de_novo" }

      expect(body["total"]).to eq(1)
      expect(body["variants"].first["pos"]).to eq(100)
    end

    it "narrows to a pass and everything stricter" do
      get "/api/analysis_runs/#{run.id}/variants", params: { pass: 1 }

      expect(body["variants"].map { |v| v["pos"] }).to eq([ 100 ])
    end

    # Without a template, pass 1 is the sequence cascade's. With one, it is that
    # cascade's own pass 1: the copy-number passes were otherwise unreachable.
    it "narrows to the named cascade's pass when a template is sent" do
      cnv = plant(pos: 400)
      RunVariant.find_by(allele: cnv).update!(first_pass_ordinal: 1, first_pass_template: FilterTemplates::CNV)
      fs = FilterSet.create!(name: "cnv_rare", version: 1,
                             definition: { "field" => "qual", "op" => "gte", "value" => 50 })
      run.analysis_passes.create!(filter_set: fs, ordinal: 1, label: "Rare", template: FilterTemplates::CNV,
                                  variant_count: 1, new_variant_count: 1, unavailable_fields: [],
                                  evaluated_at: Time.current)

      get "/api/analysis_runs/#{run.id}/variants", params: { pass: 1 }
      expect(body["variants"].map { |v| v["pos"] }).to eq([ 100 ])

      get "/api/analysis_runs/#{run.id}/variants", params: { pass: 1, template: FilterTemplates::CNV }
      expect(body["variants"].map { |v| v["pos"] }).to eq([ 400 ])
    end

    it "pages" do
      get "/api/analysis_runs/#{run.id}/variants", params: { per_page: 1, page: 2 }

      expect(body).to include("total" => 2, "page" => 2, "per_page" => 1)
      expect(body["variants"].map { |v| v["pos"] }).to eq([ 200 ])
    end

    it "clamps an absurd page size" do
      get "/api/analysis_runs/#{run.id}/variants", params: { per_page: 100_000 }
      expect(body["per_page"]).to eq(Api::AnalysisRunsController::MAX_PER_PAGE)
    end
  end
end
