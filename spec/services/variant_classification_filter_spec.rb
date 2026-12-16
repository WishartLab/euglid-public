require "rails_helper"

# The bucket names are a contract with the JS legend (spec/javascript/canonical_genome.test.js)
# and with the `classes` query parameter. Renaming one silently breaks a control
# that then toggles nothing.
RSpec.describe VariantClassificationFilter do
  describe "the bucket vocabulary" do
    it "is every colour the overlay paints, most to least actionable" do
      expect(described_class::ALL).to eq(%w[
        pathogenic likely_pathogenic conflicting uncertain_significance
        drug_response risk protective likely_benign benign unclassified
      ])
    end

    # The bug this ordering exists to prevent. ClinVar writes
    # "Conflicting_classifications_of_pathogenicity"; a bare LIKE '%pathogenic%'
    # filed all seven of the reference trio's conflicting calls as pathogenic,
    # counted them in the legend, and offered them as the run's only findings.
    it "puts conflicting ahead of pathogenic, because the string contains the word" do
      expect(described_class::ALL.index("conflicting"))
        .to be < described_class::ALL.index("uncertain_significance")
      expect(described_class::BUCKET_SQL.index("conflicting"))
        .to be < described_class::BUCKET_SQL.index("likely%pathogenic")
    end

    it "hides only the benign end by default, never the unclassified" do
      expect(described_class::HIDDEN_BY_DEFAULT).to eq(%w[benign likely_benign])
      expect(described_class::DEFAULT).to include("unclassified")
    end
  end

  describe ".requested" do
    it "falls back to the default for absent, empty and unrecognised input" do
      expect(described_class.requested(nil)).to eq(described_class::DEFAULT)
      expect(described_class.requested("")).to eq(described_class::DEFAULT)
      # A stale bookmark narrows to nothing recognisable; that degrades to the
      # default rather than erroring or returning an empty map.
      expect(described_class.requested("nonsense,alsonot")).to eq(described_class::DEFAULT)
    end

    it "accepts a list, ignores case and whitespace, and takes 'all'" do
      expect(described_class.requested("Pathogenic, benign")).to eq(%w[pathogenic benign])
      expect(described_class.requested("all")).to eq(described_class::ALL)
    end
  end

  # The bug this exists to prevent: the tally is cached under run.updated_at,
  # which never changes for a finished run, so a deploy that corrected the
  # bucketing kept serving the previous rules' answer — seven conflicting calls
  # still reported as pathogenic, on a map that had already started painting
  # them purple.
  describe "LOGIC_VERSION" do
    it "is derived from the bucketing itself, so nothing has to be bumped by hand" do
      expect(described_class::LOGIC_VERSION).to match(/\A[0-9a-f]{12}\z/)
      expect(described_class::LOGIC_VERSION)
        .to eq(Digest::SHA256.hexdigest(described_class::BUCKET_SQL).first(12))
    end

    it "changes when the bucketing changes" do
      altered = described_class::BUCKET_SQL.sub("'#{described_class::CONFLICTING}'", "'something_else'")
      expect(altered).not_to eq(described_class::BUCKET_SQL)
      expect(Digest::SHA256.hexdigest(altered).first(12)).not_to eq(described_class::LOGIC_VERSION)
    end
  end
end
