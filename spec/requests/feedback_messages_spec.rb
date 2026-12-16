require "rails_helper"

RSpec.describe "The Contact page's message form", type: :request do
  include Devise::Test::IntegrationHelpers

  let(:valid) { { feedback: { topic: "problem", body: "The map does not load for job_000000000000.", email: "reader@example.org" } } }

  before { allow(FeedbackDeliveryJob).to receive(:perform_async) }

  it "stores the message and queues its email when mail is configured" do
    allow(FeedbackMessage).to receive(:mail_configured?).and_return(true)

    expect { post "/feedback", params: valid, as: :json }.to change(FeedbackMessage, :count).by(1)

    expect(response).to have_http_status(:created)
    message = FeedbackMessage.last
    expect(message).to have_attributes(topic: "problem", email: "reader@example.org", user: nil, emailed_at: nil)
    expect(FeedbackDeliveryJob).to have_received(:perform_async).with(message.id)
  end

  it "stores the message without queueing an email when mail is not configured" do
    allow(FeedbackMessage).to receive(:mail_configured?).and_return(false)

    expect { post "/feedback", params: valid, as: :json }.to change(FeedbackMessage, :count).by(1)
    expect(response).to have_http_status(:created)
    expect(FeedbackDeliveryJob).not_to have_received(:perform_async)
  end

  it "says what is wrong with an invalid message" do
    post "/feedback", params: { feedback: { topic: "problem", body: "short", email: "nope" } }, as: :json

    expect(response).to have_http_status(:unprocessable_entity)
    expect(response.parsed_body["errors"]).to include(a_string_matching(/Body is too short/), a_string_matching(/Email is invalid/))
    expect(FeedbackMessage.count).to eq(0)
  end

  it "answers a filled honeypot like a success and keeps nothing" do
    expect { post "/feedback", params: valid.merge(website: "http://spam.example"), as: :json }
      .not_to change(FeedbackMessage, :count)

    expect(response).to have_http_status(:created)
    expect(response.parsed_body).to eq("ok" => true)
    expect(FeedbackDeliveryJob).not_to have_received(:perform_async)
  end

  it "links a signed-in reviewer's account" do
    user = User.create!(email: "reviewer@example.org", password: "correct-horse-battery-staple", reviewer: true)
    sign_in user

    post "/feedback", params: valid, as: :json

    expect(FeedbackMessage.last.user).to eq(user)
  end

  it "is throttled per client" do
    original_store = Rack::Attack.cache.store
    Rack::Attack.enabled = true
    Rack::Attack.cache.store = ActiveSupport::Cache::MemoryStore.new

    6.times { post "/feedback", params: valid, as: :json, headers: { "REMOTE_ADDR" => "203.0.113.9" } }

    expect(response).to have_http_status(:too_many_requests)
    expect(FeedbackMessage.count).to eq(5)
  ensure
    Rack::Attack.enabled = false
    Rack::Attack.cache.store = original_store
    Rack::Attack.reset!
  end
end
