require "rails_helper"
require "tmpdir"

RSpec.describe ValidationReport do
  let(:summary) do
    { "schema_version" => 1, "measurement" => "measured", "status" => "completed", "kind" => "pilot",
      "selection" => [ {} ], "transfer" => [], "assemblies" => [ {} ], "methods" => {}, "software_versions" => {},
      "title" => "Pilot", "limitations" => [], "date" => "2026-10-07", "manifest_sha256" => "a" * 64 }
  end

  it "rejects synthetic, failed and empty validation runs" do
    expect(described_class.validate!(summary)).to eq(summary)
    [ { "measurement" => "synthetic" }, { "status" => "failed" }, { "selection" => [] } ].each do |change|
      expect { described_class.validate!(summary.merge(change)) }.to raise_error(ArgumentError)
    end
  end

  describe "transfer ladders" do
    let(:ladder) do
      summary.except("selection").merge("kind" => "ladder", "complete" => true, "cutoffs" => [ {} ], "rungs" => [ {} ],
                                         "transfer" => [ {} ])
    end

    it "accepts only a report that covers every pair" do
      expect(described_class.validate_ladder!(ladder)).to eq(ladder)
      [ { "complete" => false }, { "cutoffs" => [] }, { "rungs" => [] }, { "kind" => "pilot" },
        { "measurement" => "synthetic" } ].each do |change|
        expect { described_class.validate_ladder!(ladder.merge(change)) }.to raise_error(ArgumentError, /every pair/)
      end
    end

    it "checks the ladder's own artifacts before publishing beside the held-out run" do
      Dir.mktmpdir do |directory|
        File.write(File.join(directory, "summary.json"), ladder.merge("artifacts" => {}).to_json)
        expect(FileUtils).not_to receive(:cp)
        expect { described_class.publish!(directory) }.to raise_error(ArgumentError, /checksum differs: transfer.csv/)
      end
    end
  end

  it "rejects changed or missing artifacts before publishing" do
    Dir.mktmpdir do |directory|
      File.write(File.join(directory, "summary.json"), summary.merge("artifacts" => {}).to_json)
      expect { described_class.publish!(directory) }.to raise_error(ArgumentError, /checksum differs/)
    end
  end
end
