require "rails_helper"

RSpec.describe ClinvarVariant do
  describe ".significant_clnsig?" do
    # Mirrors bioservice/services/significance.py: significant iff at least one
    # meaningful (non-no-info) token is something other than benign/likely benign.
    {
      "Pathogenic"                                    => true,
      "Likely_pathogenic"                             => true,
      "Pathogenic/Likely_pathogenic"                  => true,
      "Uncertain_significance"                        => true,
      "Conflicting_interpretations_of_pathogenicity"  => true,
      "drug_response"                                 => true,
      "risk_factor"                                   => true,
      "Benign/Likely_benign|risk_factor"              => true,  # risk_factor is meaningful
      "Benign"                                        => false,
      "Likely_benign"                                 => false,
      "Benign/Likely_benign"                          => false,
      "not_provided"                                  => false,
      "."                                             => false,
      ""                                              => false,
      nil                                             => false
    }.each do |clnsig, expected|
      it "returns #{expected} for #{clnsig.inspect}" do
        expect(described_class.significant_clnsig?(clnsig)).to eq(expected)
      end
    end
  end

  describe ".significance_reason" do
    it "tags significant values" do
      expect(described_class.significance_reason("Pathogenic")).to eq("clinvar:Pathogenic")
    end

    it "is blank for non-significant values" do
      expect(described_class.significance_reason("Benign")).to eq("")
    end
  end

  describe "instance predicates" do
    it "#significant? / #benign? agree with the classifier" do
      expect(build(:clinvar_variant, clinical_significance: "Pathogenic")).to be_significant
      expect(build(:clinvar_variant, :benign_combo)).not_to be_significant
      expect(build(:clinvar_variant, :benign_combo)).to be_benign
      expect(build(:clinvar_variant, clinical_significance: "Pathogenic")).not_to be_benign
    end

    it "#review_stars maps ClinVar review status to a 0–4 rating" do
      expect(build(:clinvar_variant, :practice_guideline).review_stars).to eq(4)
      expect(build(:clinvar_variant, :expert_panel).review_stars).to eq(3)
      expect(build(:clinvar_variant, review_status: "criteria_provided,_single_submitter").review_stars).to eq(1)
      expect(build(:clinvar_variant, review_status: "no_assertion_criteria_provided").review_stars).to eq(0)
      expect(build(:clinvar_variant, review_status: "something_unknown").review_stars).to be_nil
    end
  end

  describe "significance scopes" do
    let!(:pathogenic) { create(:clinvar_variant, clinical_significance: "Pathogenic") }
    let!(:likely_p)   { create(:clinvar_variant, :likely_pathogenic) }
    let!(:uncertain)  { create(:clinvar_variant, :uncertain) }
    let!(:benign)     { create(:clinvar_variant, :benign) }
    let!(:benign_cmb) { create(:clinvar_variant, :benign_combo) }
    let!(:not_prov)   { create(:clinvar_variant, :not_provided) }

    it ".significant excludes pure-benign and no-info rows" do
      expect(described_class.significant).to contain_exactly(pathogenic, likely_p, uncertain)
    end

    it ".not_significant is the complement" do
      expect(described_class.not_significant).to contain_exactly(benign, benign_cmb, not_prov)
    end

    it ".pathogenic matches Pathogenic and Likely_pathogenic" do
      expect(described_class.pathogenic).to contain_exactly(pathogenic, likely_p)
    end

    it ".benign matches benign and combined benign rows" do
      expect(described_class.benign).to contain_exactly(benign, benign_cmb)
    end

    it ".uncertain matches VUS rows" do
      expect(described_class.uncertain).to contain_exactly(uncertain)
    end
  end

  describe "review-status scopes" do
    let!(:expert)   { create(:clinvar_variant, :expert_panel) }
    let!(:practice) { create(:clinvar_variant, :practice_guideline) }
    let!(:single)   { create(:clinvar_variant, review_status: "criteria_provided,_single_submitter") }

    it ".reviewed_by_expert_panel" do
      expect(described_class.reviewed_by_expert_panel).to contain_exactly(expert)
    end

    it ".criteria_provided matches criteria-provided rows" do
      expect(described_class.criteria_provided).to contain_exactly(single)
    end
  end
end
