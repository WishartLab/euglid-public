FactoryBot.define do
  factory :chromosome do
    genome
    sequence(:chr_accession) { |n| "NC_#{n.to_s.rjust(6, '0')}.1" }
    sequence_length          { 230_218 }
  end
end
