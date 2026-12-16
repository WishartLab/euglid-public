require "rails_helper"

RSpec.describe StudyDesignResolver do
  describe ".resolve" do
    it "is singleton for one sample" do
      expect(described_class.resolve(sample_count: 1, roles: [ "proband" ])).to eq("singleton")
    end

    it "is sites_only for zero samples" do
      expect(described_class.resolve(sample_count: 0)).to eq("sites_only")
    end

    it "is a trio for a proband + two parents" do
      expect(described_class.resolve(sample_count: 3, roles: %w[proband mother father])).to eq("trio")
    end

    it "is a duo for a proband + one parent, but a cohort for two unrelated samples" do
      expect(described_class.resolve(sample_count: 2, roles: %w[proband mother])).to eq("duo")
      expect(described_class.resolve(sample_count: 2, roles: [ nil, nil ])).to eq("cohort")
    end

    it "is a quad for a proband + two parents + sibling" do
      expect(described_class.resolve(sample_count: 4, roles: %w[proband mother father sibling])).to eq("quad")
    end

    it "falls back to cohort for many samples without family roles" do
      expect(described_class.resolve(sample_count: 20, roles: Array.new(20))).to eq("cohort")
    end
  end

  describe ".suggest_role" do
    it "reads TCAG _C_/_M_/_F_ id hints" do
      expect(described_class.suggest_role("NEWGS01_C_00_0001")).to eq("proband")
      expect(described_class.suggest_role("NEWGS01_M_00_0002")).to eq("mother")
      expect(described_class.suggest_role("NEWGS01_F_00_0003")).to eq("father")
    end

    it "returns nil when there is no clear hint (never guesses from a plain id)" do
      expect(described_class.suggest_role("HG002")).to be_nil
    end
  end
end
