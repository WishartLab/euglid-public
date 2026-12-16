require "rails_helper"

# X9: ClinVar and gnomAD constraint on the GRCh38 reference map. The data were
# loaded for the VCF workbench and nothing on the reference map showed them.
RSpec.describe "Known human variation on the reference map", type: :request do
  let(:human) { Grch38Contigs::ASSEMBLY_ACCESSION }

  def clinvar!(id, pos, significance, review: "criteria_provided,_single_submitter", chrom: "chr17")
    ClinvarVariant.create!(variation_id: id, chrom: chrom, pos: pos, ref: "C", alt: "T",
                           clinical_significance: significance, review_status: review,
                           gene_symbol: "BRCA1", conditions: [ "Hereditary breast ovarian cancer syndrome" ])
  end

  before do
    clinvar!(1, 43_045_000, "Pathogenic", review: "reviewed_by_expert_panel")
    clinvar!(2, 43_046_000, "Likely_pathogenic")
    clinvar!(3, 43_047_000, "Benign")
    clinvar!(4, 43_048_000, "Conflicting_classifications_of_pathogenicity")
    clinvar!(5, 43_049_000, "Pathogenic", chrom: "chr18")
  end

  def window(**params)
    get "/api/genomes/#{human}/known_variants",
        params: { contig: "NC_000017.11", start: 43_000_000, stop: 43_100_000, **params }
    JSON.parse(response.body)
  end

  it "returns ClinVar's pathogenic side in the window, with stars and the release" do
    ReferenceDataRelease.record!(source: "clinvar", version: "2026-08-04", record_count: 5, sha256: "a" * 64)
    body = window

    expect(response).to have_http_status(:ok)
    expect(body["variants"].map { |v| [ v["variation_id"], v["significance"], v["stars"] ] })
      .to eq([ [ 1, "Pathogenic", 3 ], [ 2, "Likely_pathogenic", 1 ] ])
    expect(body).to include("total" => 2, "truncated" => false)
    expect(body.dig("region", "label")).to eq("chr17")
    expect(body.dig("release", "version")).to eq("2026-08-04")
    expect(body["variants"].first["condition"]).to eq("Hereditary breast ovarian cancer syndrome")
  end

  it "returns every classification on request" do
    expect(window(classes: "all")["variants"].map { |v| v["variation_id"] }).to eq([ 1, 2, 3, 4 ])
  end

  it "refuses a window too wide to draw, and any genome but GRCh38" do
    window(start: 1, stop: KnownVariation::MAX_WINDOW + 1)
    expect(response).to have_http_status(:bad_request)
    expect(JSON.parse(response.body)["error"]).to include("zoom in")

    get "/api/genomes/GCF_000146045.2/known_variants", params: { contig: "NC_001133.9", start: 1, stop: 10 }
    expect(response).to have_http_status(:not_found)
  end

  it "gives each gene's constraint on its MANE Select transcript" do
    ReferenceEvidenceRecord.create!(source: "gnomad_constraint", record_key: "BRCA1:ENST1", gene_symbol: "BRCA1",
                                    payload: { "lof.oe_ci.upper" => 0.9, "mane_select" => "false" })
    ReferenceEvidenceRecord.create!(source: "gnomad_constraint", record_key: "BRCA1:ENST2", gene_symbol: "BRCA1",
                                    payload: { "lof.oe_ci.upper" => 0.22, "lof.pLI" => 1.0, "mane_select" => "true" })

    get "/api/genomes/#{human}/gene_constraint"
    body = JSON.parse(response.body)

    expect(response).to have_http_status(:ok)
    expect(body.dig("genes", "BRCA1")).to include("loeuf" => 0.22, "pli" => 1.0)
  end

  it "keeps the constraint reply until gnomAD constraint is loaded again, as the same JSON" do
    ReferenceEvidenceRecord.create!(source: "gnomad_constraint", record_key: "TP53:ENST1", gene_symbol: "TP53",
                                    payload: { "lof.oe_ci.upper" => 0.45, "lof.pLI" => 0.99, "mane_select" => "true" })
    allow(Rails).to receive(:cache).and_return(ActiveSupport::Cache::MemoryStore.new)
    known = KnownVariation.new(human)

    first = known.gene_constraint_json
    expect(first).to eq(known.gene_constraint.to_json)
    allow(ActiveRecord::Base.connection).to receive(:select_rows).and_call_original
    expect(known.gene_constraint_json).to eq(first)
    expect(ActiveRecord::Base.connection).not_to have_received(:select_rows)

    ReferenceEvidenceRecord.create!(source: "gnomad_constraint", record_key: "BRCA2:ENST1", gene_symbol: "BRCA2",
                                    payload: { "lof.oe_ci.upper" => 0.3 }, created_at: 1.minute.from_now)
    expect(JSON.parse(known.gene_constraint_json)["genes"]).to include("BRCA2", "TP53")
  end
end
