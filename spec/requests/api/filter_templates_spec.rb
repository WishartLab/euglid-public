require "rails_helper"

# F4. The API has accepted `filter_template` since the templates landed and the
# upload form never sent it, so every web submission ran the default cascade and
# the published methods — the ones F5, F5b and F8 exist to reproduce — were
# reachable only from the command line.
#
# The list is served rather than hardcoded in the form because FilterTemplates
# already knows the names, which are copy-number, and what each is for. A second
# copy in JavaScript is a second thing to forget when a cascade is added.
RSpec.describe "Api::FilterTemplates", type: :request do
  it "offers every cascade a submission may name" do
    get "/api/filter_templates"

    expect(response).to have_http_status(:ok)
    names = JSON.parse(response.body)["templates"].map { |t| t["name"] }
    expect(names).to match_array(FilterTemplates.names)
  end

  it "says which are copy-number, because those run alongside rather than instead" do
    get "/api/filter_templates"
    by_name = JSON.parse(response.body)["templates"].index_by { |t| t["name"] }

    expect(by_name["newgs_cnv"]["kind"]).to eq("cnv")
    expect(by_name["newgs_snv"]["kind"]).to eq("snv")
  end

  it "marks exactly one default, so the form has something to pre-select" do
    get "/api/filter_templates"
    templates = JSON.parse(response.body)["templates"]

    defaults = templates.select { |t| t["default"] }
    expect(defaults.map { |t| t["name"] }).to eq([ FilterTemplates::DEFAULT ])
  end

  it "says which cascades need fields only some files carry, and which the form does not offer" do
    get "/api/filter_templates"
    by_name = JSON.parse(response.body)["templates"].index_by { |t| t["name"] }

    expect(by_name["giab_benchmark"]).to include("requires_info" => %w[platforms difficultregion], "offered" => true)
    expect(by_name["newgs_cnv"]).to include("offered" => false)
    expect(by_name["rare_disease"]).to include("requires_info" => [], "offered" => true)
  end

  it "describes every cascade it offers" do
    # A template a submitter can choose and cannot understand is a trap: the
    # NeWGS sequence cascade needs VQSLOD and the GIAB one needs fields no other
    # VCF carries, and picking either by name alone produces a run of NOT
    # EVALUATED passes that looks like a filtering result.
    get "/api/filter_templates"

    JSON.parse(response.body)["templates"].each do |t|
      expect(t["label"]).to be_present, "#{t['name']} has no label"
      expect(t["summary"]).to be_present, "#{t['name']} has no summary"
    end
  end
end
