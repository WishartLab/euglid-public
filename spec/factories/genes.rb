FactoryBot.define do
  factory :gene do
    genome
    sequence(:gene_id)   { |n| 1_000_000 + n }
    sequence(:symbol)    { |n| "GENE#{n}" }
    sequence(:locus_tag) { |n| "YAL#{n.to_s.rjust(3, '0')}C" }
    start                { 1 }
    stop                 { 1000 }
  end
end
