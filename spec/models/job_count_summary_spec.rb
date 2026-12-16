require "rails_helper"

# Two integers for the header badge, and one detail that fails silently.
#
# `group(:status).count` keys a PostgreSQL enum column by String. Slicing that
# with the symbols in ACTIVE_STATUSES matches nothing, so the badge would report
# zero running jobs forever and no error would ever be raised.
RSpec.describe Job, ".count_summary" do
  def job(status) = Job.create!(job_type: :vcf_file, status: status)

  it "counts every job and the running ones separately" do
    job(:pending)
    job(:running)
    job(:completed)
    job(:failed)

    expect(described_class.count_summary(Job.all)).to eq(total: 4, active: 2)
  end

  it "treats queued as active" do
    job(:queued)

    expect(described_class.count_summary(Job.all)).to eq(total: 1, active: 1)
  end

  it "is zero for an empty relation" do
    expect(described_class.count_summary(Job.none)).to eq(total: 0, active: 0)
  end

  it "counts only the relation it is given" do
    mine = Job.create!(job_type: :vcf_file, status: :running, claim_digest: "mine")
    job(:running)

    expect(described_class.count_summary(Job.where(id: mine.id))).to eq(total: 1, active: 1)
  end

  # The regression this file exists for: every status the scope calls active must
  # survive the round trip through the grouped count's string keys.
  it "matches the active scope for every status" do
    Job::ACTIVE_STATUSES.each { |status| job(status) }
    %i[completed failed cancelled].each { |status| job(status) }

    summary = described_class.count_summary(Job.all)
    expect(summary[:active]).to eq(Job.active.count)
    expect(summary[:total]).to eq(Job.count)
  end
end
