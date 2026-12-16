FactoryBot.define do
  factory :transcript do
    genome
    chromosome_accession { "NC_001133.9" }
    sequence(:transcript_accession) { |n| "NM_#{n.to_s.rjust(9, '0')}.1" }
    sequence(:transcript_gff_id)    { |n| "rna-NM_#{n.to_s.rjust(9, '0')}.1" }
    sequence(:gene_gff_id)          { |n| "gene-YAL#{n.to_s.rjust(3, '0')}W" }
    sequence(:ncbi_gene_id)         { |n| (850_000 + n).to_s }
    gene_symbol       { "SNC1" }
    feature_type      { "mRNA" }
    gene_biotype      { "protein_coding" }
    orientation       { "plus" }
    is_representative { true }

    # Two exons with a 113 bp intron — the real SNC1 structure.
    exons      { [ [ 87286, 87387 ], [ 87501, 87752 ] ] }
    cds        { [ [ 87286, 87387 ], [ 87501, 87752 ] ] }
    cds_phases { [ 0, 0 ] }
    exon_count { 2 }
    start      { 87286 }
    stop       { 87752 }

    trait :single_exon do
      exons      { [ [ 1000, 2000 ] ] }
      cds        { [ [ 1000, 2000 ] ] }
      exon_count { 1 }
      start      { 1000 }
      stop       { 2000 }
    end

    trait :non_coding do
      feature_type { "tRNA" }
      gene_biotype { "tRNA" }
      cds          { [] }
      cds_phases   { [] }
    end

    trait :minus_strand do
      orientation { "minus" }
    end
  end
end
