require "rails_helper"

# somalier's pairs judged against the declared pedigree. The numbers are somalier
# 0.3.7's for the CEPH trio (NA12878 with NA12891 and NA12892), and the failures
# are that trio with a stranger, a sibling or the proband's own sample swapped in.
RSpec.describe FamilyCheck do
  def pair(a, b, relatedness, ibs0, sites = 13_000)
    { "sample_a" => a, "sample_b" => b, "relatedness" => relatedness, "ibs0" => ibs0, "n" => sites }
  end

  let(:trio) { [ [ "NA12878", Sample::PROBAND ], [ "NA12891", Sample::FATHER ], [ "NA12892", Sample::MOTHER ] ] }
  let(:ceph) do
    [ pair("NA12878", "NA12891", 0.505, 0, 12_938), pair("NA12878", "NA12892", 0.502, 2, 13_104),
      pair("NA12891", "NA12892", 0.012, 1_332, 12_952) ]
  end

  def verdicts(family) = family["relationships"].to_h { |r| [ r["role"], r["verdict"] ] }

  it "holds the CEPH trio as declared, and reports the parents unrelated" do
    family = described_class.judge(trio, ceph)

    expect(family["status"]).to eq("consistent")
    expect(verdicts(family)).to eq("father" => "consistent", "mother" => "consistent")
    expect(family["relationships"].first).to include("relatedness" => 0.505, "ibs0" => 0, "sites" => 12_938)
    expect(family["parents"]).to include("related" => false)
    expect(family["problems"]).to be_empty
  end

  it "fails a declared father who is unrelated to the proband" do
    family = described_class.judge(trio, [ pair("NA12878", "NA12891", 0.01, 1_300), *ceph.drop(1) ])

    expect(family["status"]).to eq("problem")
    expect(verdicts(family)["father"]).to eq("problem")
    expect(family["problems"].sole).to start_with("the declared father is not related to the proband")
  end

  # First degree by relatedness, but sharing no allele at a few percent of sites:
  # a sibling, not a parent.
  it "fails a declared parent who is first degree but not a parent" do
    family = described_class.judge(trio, [ pair("NA12878", "NA12891", 0.49, 380), *ceph.drop(1) ])

    expect(family["problems"].sole).to include("first-degree to the proband but not a parent")
  end

  it "fails a parent who is the proband's own sample, and names them as one person" do
    family = described_class.judge(trio, [ pair("NA12878", "NA12891", 0.99, 0), *ceph.drop(1) ])

    expect(family["problems"]).to include(a_string_including("the proband's own sample"),
                                          "NA12878 and NA12891 are the same person (relatedness 0.99)")
  end

  it "does not judge a pair that shares too few sites" do
    family = described_class.judge(trio, [ pair("NA12878", "NA12891", 0.01, 3, 400), *ceph.drop(1) ])

    expect(verdicts(family)["father"]).to eq("not_assessed")
    expect(family["status"]).to eq("consistent")
  end

  it "reports related parents without failing the family" do
    family = described_class.judge(trio, [ *ceph.first(2), pair("NA12891", "NA12892", 0.13, 600) ])

    expect(family["status"]).to eq("consistent")
    expect(family["parents"]).to include("related" => true, "relatedness" => 0.13)
  end

  it "reads the verdict back for the suggesters" do
    run = AnalysisRun.new(tool_versions: { "_relatedness" => { "status" => "complete",
      "family" => described_class.judge(trio, [ pair("NA12878", "NA12891", 0.01, 1_300), *ceph.drop(1) ]) } })
    check = described_class.new(run)

    expect(check.parent_problem).to start_with("the declared father is not related")
    expect(check.problem_for("mother")).to be_nil
    expect(check.context["parents"].keys).to eq([ "father" ])
    expect(described_class.new(AnalysisRun.new(tool_versions: {})).context).to be_nil
  end
end
