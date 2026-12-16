require "rails_helper"

RSpec.describe SampleSexResolver do
  let(:check) do
    { "method" => "bcftools stats", "samples" => {
      "A" => { "call" => "male", "het_fraction" => 0.02 },
      "B" => { "call" => "female", "het_fraction" => 0.6 },
      "C" => { "call" => "unclear", "het_fraction" => 0.25 }
    } }
  end

  it "uses a declaration, then a clear chrX reading, and says which" do
    used, receipt = described_class.resolve(declared: { "A" => nil, "B" => "male", "C" => nil }, check: check)

    expect(used).to eq("A" => "male", "B" => "male")
    samples = receipt["_sex"]["samples"]
    expect(samples["A"]).to include("used" => "male", "source" => "inferred", "conflict" => false)
    expect(samples["B"]).to include("used" => "male", "source" => "declared", "inferred" => "female", "conflict" => true)
    expect(samples["C"]).to include("inferred" => "unclear", "conflict" => false)
    expect(samples["C"]).not_to have_key("used")
    expect(receipt["_sex"]["method"]).to eq("bcftools stats")
  end

  it "says nothing about a run with no samples to speak of" do
    expect(described_class.resolve(declared: {}, check: nil)).to eq([ {}, {} ])
  end
end
