require "rails_helper"

RSpec.describe "A job page that will not open", type: :request do
  let(:job) do
    Job.create!(job_type: :vcf_file, status: :completed, completed_at: Time.current,
                claim_digest: Digest::SHA256.hexdigest(SecureRandom.urlsafe_base64(32)))
  end

  %w[/jobs /results /variants].each do |prefix|
    it "names every cause and the share link on #{prefix}, the same for a missing job and another's" do
      get "#{prefix}/job_000000000000"
      expect(response).to redirect_to(root_path)
      missing = flash[:alert]

      get "#{prefix}/#{job.job_id}"
      expect(response).to redirect_to(root_path)

      expect(flash[:alert]).to eq(missing)
      expect(missing).to include("another browser or account", "deleted", "share link",
                                 "Results are kept for 7 days, or 30 days for a signed-in account.")
    end
  end
end
