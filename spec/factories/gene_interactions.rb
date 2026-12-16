FactoryBot.define do
  factory :gene_interaction do
    genome             { source_gene&.genome || target_gene&.genome || association(:genome) }
    source_gene        { association(:gene, genome: genome) }
    target_gene        { association(:gene, genome: genome) }
    interaction_type   { "activates" }
    confidence         { "high" }
    source_db          { "trrust" }
    sequence(:source_record_id) { |n| "rec-#{n}" }
    evidence           { "TRRUST mode=Activation" }
    pubmed_ids         { %w[1111 2222] }
  end
end
