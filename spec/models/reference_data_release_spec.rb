require "rails_helper"

# X4: a run's receipt names the release of every database-backed catalog it
# read. The release is stamped onto the run when a stage reads it, so a later
# reload cannot rewrite what an earlier run says it used.
RSpec.describe ReferenceDataRelease do
  it "stamps what is loaded now, with when and which file" do
    described_class.record!(source: "clinvar", version: "2026-08-04", record_count: 10, sha256: "a" * 64)

    stamp = described_class.stamp("clinvar")["clinvar"]
    expect(stamp).to include("version" => "2026-08-04", "sha256" => "a" * 12)
    expect(Time.iso8601(stamp["loaded_at"])).to be_within(60).of(Time.current)
  end

  it "says a catalog loaded before releases were recorded is unknown, not absent" do
    expect(described_class.stamp("clinvar", "uniprot_features"))
      .to eq("clinvar" => { "version" => described_class::NOT_RECORDED },
             "uniprot_features" => { "version" => described_class::NOT_RECORDED })
  end

  it "separates a file that states no release from a load that recorded none" do
    described_class.record!(source: "gencc", version: nil, record_count: 1, sha256: "b" * 64)

    expect(described_class.stamp("gencc")["gencc"]["version"]).to eq("not stated by the source file")
  end

  it "replaces the row for a source on reload" do
    described_class.record!(source: "clinvar", version: "2026-08-04", record_count: 1, sha256: "a" * 64)
    described_class.record!(source: "clinvar", version: "2026-10-20", record_count: 2, sha256: "c" * 64)

    expect(described_class.where(source: "clinvar").pluck(:version, :record_count)).to eq([ [ "2026-10-20", 2 ] ])
  end
end
