require "rails_helper"

RSpec.describe "Rack::Attack job submission limiting", type: :request do
  around do |example|
    original_store = Rack::Attack.cache.store
    Rack::Attack.enabled = true
    Rack::Attack.cache.store = ActiveSupport::Cache::MemoryStore.new
    example.run
  ensure
    Rack::Attack.enabled = false
    Rack::Attack.cache.store = original_store
    Rack::Attack.reset!
  end

  it "registers only the focused production throttle" do
    expect(Rack::Attack.throttles.keys).to include("jobs/client")
    expect(Rack::Attack.throttles.keys).not_to include("req/ip")
    expect(Rack::Attack.blocklists).to be_empty
    expect(Rack::Attack.safelists).to be_empty
  end

  it "returns 429 with Retry-After after five job submissions from one IP" do
    6.times do
      post "/api/jobs/reference",
           params: { accession: "invalid" },
           headers: { "REMOTE_ADDR" => "203.0.113.5" }
    end

    expect(response).to have_http_status(:too_many_requests)
    expect(response.headers["Retry-After"]).to be_present
    expect(JSON.parse(response.body)["error"]).to match(/rate limit/i)
  end

  it "does not apply the job limit to ordinary read-only API use" do
    10.times { get "/api/health", headers: { "REMOTE_ADDR" => "203.0.113.5" } }

    expect(response).not_to have_http_status(:too_many_requests)
  end
end
