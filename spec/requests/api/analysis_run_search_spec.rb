require "rails_helper"

# The candidate list's search, prioritization and order, over the wire.
#
# The point of these is the reporting rather than the filtering: the services have
# their own specs for what matches. What this pins is that a narrowing which could
# not be evaluated reaches the client as such — the contract a filter pass already
# holds with `unavailable_fields`, extended to the controls a reviewer drives by
# hand.
RSpec.describe "Api::AnalysisRuns search and ranking", type: :request do
  let(:job) { Job.create!(job_type: :vcf_file, status: :completed, claim_digest: claim_as!) }
  let(:run) do
    AnalysisRun.create!(
      job: job, assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
      annotation_provider: AnalysisRun::PROVIDER_NATIVE, study_design: AnalysisRun::TRIO,
      available_fields: %w[gene_symbol clinvar_conditions acmg_criteria acmg_classification
                           phenotype_match gnomad_genome_all],
      records_in: 3, records_loaded: 3, records_rejected: 0
    )
  end

  def plant(pos:, payload: {}, inheritance: nil, ordinal: 1)
    hash = Allele.canonical_hash(assembly_accession: run.assembly_accession,
      chromosome_accession: "NC_000001.11", pos: pos, ref: "A", alt: "G")
    allele = Allele.create!(assembly_accession: run.assembly_accession,
      chromosome_accession: "NC_000001.11", chrom_label: "chr1", pos: pos, end_pos: pos,
      ref: "A", alt: "G", allele_hash: hash, variant_class: Allele::SNV)
    RunVariant.create!(analysis_run: run, allele: allele, inheritance: inheritance,
                       first_pass_ordinal: ordinal, first_pass_template: FilterTemplates::DEFAULT)
    AlleleAnnotation.create!(allele: allele, analysis_run: run,
                             source_key: AlleleAnnotation::NATIVE_SOURCE, payload: payload)
    allele
  end

  def body = JSON.parse(response.body)

  describe "GET /api/analysis_runs/:id/leading_candidates" do
    it "lists the run's strong candidates for its owner, and nobody else" do
      plant(pos: 100, payload: { "gene_symbol" => "SCN1A", "acmg_classification" => "likely_pathogenic" })

      get "/api/analysis_runs/#{run.id}/leading_candidates"

      expect(response).to have_http_status(:ok)
      expect(body).to include("total" => 1, "exomiser_top" => 10)
      expect(body["candidates"].sole).to include("gene" => "SCN1A", "suggested" => "likely_pathogenic")

      other = AnalysisRun.create!(job: Job.create!(job_type: :vcf_file, status: :completed),
                                  assembly_accession: run.assembly_accession,
                                  annotation_provider: AnalysisRun::PROVIDER_NATIVE, study_design: AnalysisRun::TRIO)
      get "/api/analysis_runs/#{other.id}/leading_candidates"
      expect(response).to have_http_status(:not_found)
    end
  end

  describe "GET /api/analysis_runs/:id/variants" do
    it "defaults to evidence order and says so" do
      benign = plant(pos: 100, payload: { "acmg_classification" => "benign" }, ordinal: 1)
      pathogenic = plant(pos: 200, payload: { "acmg_classification" => "pathogenic" }, ordinal: 3)

      get "/api/analysis_runs/#{run.id}/variants", params: { classes: "all" }

      expect(response).to have_http_status(:ok)
      expect(body["sort"]).to eq("evidence")
      expect(body["variants"].map { |v| v["allele_id"] }).to eq([ pathogenic.id, benign.id ])
    end

    # The order this endpoint used to return unconditionally. Kept reachable
    # because a version is a claim about a definition, and somebody reading a run
    # against an older note needs the old view.
    it "restores the previous pass order on sort=pass" do
      plant(pos: 100, payload: { "acmg_classification" => "benign" }, ordinal: 1)
      plant(pos: 200, payload: { "acmg_classification" => "pathogenic" }, ordinal: 3)

      get "/api/analysis_runs/#{run.id}/variants", params: { classes: "all", sort: "pass" }

      expect(body["sort"]).to eq("pass")
      expect(body["variants"].first["first_pass_ordinal"]).to eq(1)
    end

    # A run whose submitter gave the patient's phenotype comes back ranked against
    # it without being asked, and the evidence order stays one parameter away.
    it "defaults to Exomiser's order on a run Exomiser ranked, and offers it only there" do
      get "/api/analysis_runs/#{run.id}/variants", params: { classes: "all" }
      expect(body["sorts"]).to eq(%w[evidence pass position])

      run.update!(available_fields: run.available_fields + %w[exomiser_rank])
      pathogenic = plant(pos: 100, payload: { "acmg_classification" => "pathogenic", "exomiser_rank" => 9 })
      fits = plant(pos: 200, payload: { "acmg_classification" => "uncertain_significance", "exomiser_rank" => 1 })
      unranked = plant(pos: 300, payload: { "acmg_classification" => "likely_pathogenic", "exomiser_rank" => nil })

      get "/api/analysis_runs/#{run.id}/variants", params: { classes: "all" }

      expect(body["sort"]).to eq("exomiser")
      expect(body["sorts"]).to eq(%w[evidence exomiser pass position])
      expect(body["variants"].map { |v| v["allele_id"] }).to eq([ fits.id, pathogenic.id, unranked.id ])
      expect(body["variants"].first["annotation"]).to include("exomiser_rank" => 1)

      get "/api/analysis_runs/#{run.id}/variants", params: { classes: "all", sort: "evidence" }
      expect(body["sort"]).to eq("evidence")
      expect(body["variants"].first["allele_id"]).to eq(pathogenic.id)
    end

    it "carries each row's compound-het pairing" do
      allele = plant(pos: 100, payload: { "acmg_classification" => "pathogenic" })
      RunVariant.where(allele: allele).update_all(comp_het_group: "g1", comp_het_status: RunVariant::COMP_HET_TRANS_PHASED)

      get "/api/analysis_runs/#{run.id}/variants", params: { classes: "all" }

      expect(body["variants"].first).to include("comp_het_group" => "g1", "comp_het_status" => "trans_phased")
    end

    it "reports which ranking terms the run could answer with" do
      plant(pos: 100)
      get "/api/analysis_runs/#{run.id}/variants"

      expect(body["ranking"]).to eq(
        "classification" => true, "phenotype" => true, "inheritance" => true, "frequency" => true,
        "call_confidence" => false
      )
    end

    it "searches the evidence and reports what it searched" do
      scn2a = plant(pos: 100, payload: { "gene_symbol" => "SCN2A" })
      plant(pos: 200, payload: { "gene_symbol" => "TTN" })

      get "/api/analysis_runs/#{run.id}/variants", params: { q: "SCN2A" }

      expect(body["total"]).to eq(1)
      expect(body["variants"].first["allele_id"]).to eq(scn2a.id)
      expect(body["search"]).to include(
        "query" => "SCN2A", "applied" => [ "search" ], "unavailable_fields" => []
      )
      expect(body["search"]["searchable_fields"]).to include("gene_symbol", "clinvar_conditions")
    end

    # The failure this whole contract exists to prevent. An empty list because
    # the gene evidence was never loaded reads identically to an empty list
    # because nothing matched, and only one of them is the reader's fault.
    it "names the fields it could not consult instead of reporting an empty match" do
      run.update!(available_fields: %w[gene_symbol])
      plant(pos: 100, payload: { "gene_symbol" => "SCN2A" })

      get "/api/analysis_runs/#{run.id}/variants", params: { q: "epilepsy" }

      expect(body["total"]).to eq(0)
      expect(body["search"]["unavailable_fields"]).to include("field:clinvar_conditions")
      expect(body["search"]["searchable_fields"]).to eq([ "gene_symbol" ])
    end

    it "narrows by gene panel and names one that was never built" do
      panel = GenePanel.create!(slug: "epilepsy", name: "Epilepsy",
                                source: GenePanel::SOURCE_MANUAL, gene_count: 1)
      panel.gene_panel_members.create!(gene_symbol: "SCN2A")
      inside = plant(pos: 100, payload: { "gene_symbol" => "SCN2A" })
      plant(pos: 200, payload: { "gene_symbol" => "TTN" })

      get "/api/analysis_runs/#{run.id}/variants", params: { gene_panel: "epilepsy" }
      expect(body["variants"].map { |v| v["allele_id"] }).to eq([ inside.id ])

      get "/api/analysis_runs/#{run.id}/variants", params: { gene_panel: "nobody_built_this" }
      expect(body["total"]).to eq(0)
      expect(body["search"]["unavailable_fields"]).to eq([ "gene_panel:nobody_built_this" ])
    end

    it "narrows by phenotype fit without collapsing checked-and-unmatched into never-checked" do
      matched = plant(pos: 100, payload: { "phenotype_match" => { "terms" => [ "HP:0001250" ] } })
      unmatched = plant(pos: 200, payload: { "phenotype_match" => nil })
      plant(pos: 300, payload: { "gene_symbol" => "TTN" })

      get "/api/analysis_runs/#{run.id}/variants", params: { phenotype: "matched" }
      expect(body["variants"].map { |v| v["allele_id"] }).to eq([ matched.id ])

      get "/api/analysis_runs/#{run.id}/variants", params: { phenotype: "unmatched" }
      expect(body["variants"].map { |v| v["allele_id"] }).to eq([ unmatched.id ])
    end

    # Two things wrong with one request is two things to report. Short-circuiting
    # on the first sends the reader back for a second round.
    it "unions everything unavailable across the narrowings" do
      run.update!(available_fields: %w[gene_symbol])
      plant(pos: 100, payload: { "gene_symbol" => "SCN2A" })

      get "/api/analysis_runs/#{run.id}/variants",
          params: { q: "epilepsy", gene_panel: "nobody_built_this", phenotype: "matched" }

      expect(body["search"]["unavailable_fields"]).to include(
        "gene_panel:nobody_built_this", "field:phenotype_match", "field:clinvar_conditions"
      )
      expect(body["search"]["applied"]).to match_array(%w[gene_panel phenotype search])
    end

    it "still refuses a run this browser does not own" do
      other = Job.create!(job_type: :vcf_file, status: :completed, claim_digest: foreign_claim_digest)
      theirs = AnalysisRun.create!(
        job: other, assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
        annotation_provider: AnalysisRun::PROVIDER_NATIVE, study_design: AnalysisRun::SINGLETON
      )

      get "/api/analysis_runs/#{theirs.id}/variants", params: { q: "SCN2A" }
      expect(response).to have_http_status(:not_found)
    end
  end

  describe "GET /api/gene_panels" do
    it "lists what this server has built, with when each was resolved" do
      GenePanel.create!(slug: "epilepsy", name: "Epilepsy", source: GenePanel::SOURCE_HPO,
                        gene_count: 2207, built_at: Time.current)

      get "/api/gene_panels"

      expect(response).to have_http_status(:ok)
      expect(body["panels"].first).to include(
        "slug" => "epilepsy", "name" => "Epilepsy", "gene_count" => 2207, "source" => "hpo"
      )
      expect(body["panels"].first["built_at"]).to be_present
    end

    # A host that has run no `rake gene_panels:build_*` has no panels. That is an
    # answer, and the control hides itself rather than offering a filter that
    # could only ever return nothing.
    it "answers an empty list rather than an error where none are built" do
      get "/api/gene_panels"

      expect(response).to have_http_status(:ok)
      expect(body["panels"]).to eq([])
    end
  end
end
