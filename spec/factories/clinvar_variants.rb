FactoryBot.define do
  factory :clinvar_variant do
    sequence(:variation_id) { |n| n }
    chrom { "chr1" }
    sequence(:pos) { |n| 1_000 + n }
    ref { "A" }
    alt { "G" }
    clinical_significance { "Pathogenic" }
    review_status { "criteria_provided,_single_submitter" }

    trait :benign do
      clinical_significance { "Benign" }
    end

    trait :likely_benign do
      clinical_significance { "Likely_benign" }
    end

    trait :benign_combo do
      clinical_significance { "Benign/Likely_benign" }
    end

    trait :likely_pathogenic do
      clinical_significance { "Likely_pathogenic" }
    end

    trait :uncertain do
      clinical_significance { "Uncertain_significance" }
    end

    trait :conflicting do
      clinical_significance { "Conflicting_interpretations_of_pathogenicity" }
    end

    trait :not_provided do
      clinical_significance { "not_provided" }
    end

    trait :expert_panel do
      review_status { "reviewed_by_expert_panel" }
    end

    trait :practice_guideline do
      review_status { "practice_guideline" }
    end
  end
end
