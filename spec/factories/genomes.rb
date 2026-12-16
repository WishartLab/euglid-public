FactoryBot.define do
  factory :genome do
    sequence(:accession_number) { |n| "GCF_TEST#{n.to_s.rjust(6, '0')}.1" }
    genome_name { "Test Genome" }
    species     { "Saccharomyces cerevisiae" }
    kingdom     { "fungi" }
    status      { "complete" }
  end
end
