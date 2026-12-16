FactoryBot.define do
  factory :metabolite do
    sequence(:euklid_id) { |n| "Eug#{n.to_s.rjust(6, '0')}" }
    name    { "L-glutamate" }
    formula { "C5H9NO4" }
    smiles  { "N[C@@H](CCC(O)=O)C(O)=O" }
  end
end
