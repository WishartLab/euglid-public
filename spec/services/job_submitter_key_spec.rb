require "rails_helper"

RSpec.describe JobSubmitterKey do
  it "returns a stable opaque key instead of the raw address" do
    key = described_class.generate("203.0.113.7")

    expect(key).to eq(described_class.generate("203.0.113.7"))
    expect(key).to match(/\A[0-9a-f]{64}\z/)
    expect(key).not_to include("203.0.113.7")
  end

  it "normalizes equivalent IPv6 representations" do
    expect(described_class.generate("2001:db8::1"))
      .to eq(described_class.generate("2001:0db8:0:0:0:0:0:1"))
  end
end
