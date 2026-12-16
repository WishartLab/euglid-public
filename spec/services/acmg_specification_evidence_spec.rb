require "rails_helper"

# AcmgEvidence under a ClinGen expert panel's gene-specific rules, compiled from
# the registry's own MYH7 (GN002) and GAA (GN010) documents.
RSpec.describe AcmgEvidence do
  let(:documents) do
    JSON.parse(Rails.root.join("spec/fixtures/clingen_cspec/cspec-released.json").read).fetch("documents")
  end
  let(:myh7) { ClingenSpecification.merge(ClingenSpecification.compile(documents.first)) }
  let(:gaa) { ClingenSpecification.merge(ClingenSpecification.compile(documents.last)) }

  def payload(**overrides)
    {
      "typeseq" => "exonic", "effect" => "nonsynonymous SNV", "gene_symbol" => "MYH7",
      "gnomad_exome_all" => nil, "gnomad_genome_all" => nil
    }.merge(overrides.transform_keys(&:to_s))
  end

  let(:haploinsufficient) do
    { "gene_evidence" => { "clingen_dosage" => {
      "classifications" => [ "Sufficient Evidence for Haploinsufficiency / No Evidence for Triplosensitivity" ]
    } } }
  end

  it "withdraws a criterion the panel does not use, with its reason, and records the change" do
    nonsense = payload("effect" => "stopgain", **haploinsufficient)
    expect(described_class.assess(nonsense).codes).to include("PVS1")

    assessment = described_class.assess(nonsense, specification: myh7)

    expect(assessment.codes).not_to include("PVS1")
    expect(assessment.not_evaluated["PVS1"]).to include("Cardiomyopathy Variant Curation Expert Panel specification for MYH7",
                                                        "does not use PVS1", "EUGLID found it")
    expect(assessment.specification).to include("ids" => %w[GN002], "gene" => "MYH7")
    expect(assessment.specification["changes"]).to include(include("code" => "PVS1", "action" => "withdrawn"))
    expect(assessment.to_payload["acmg_specification"]).to eq(assessment.specification)
  end

  it "applies the panel's BA1 on gnomAD's filtering allele frequency, far below the general 5%" do
    common = payload("gnomad_exome_all" => 0.003, "gnomad_exome_af_grpmax" => 0.004, "gnomad_exome_faf95_max" => 0.0021,
                     "gnomad_exome_filter" => "PASS")
    expect(described_class.assess(common).benign_codes).not_to include("BA1")

    assessment = described_class.assess(common, specification: myh7)

    ba1 = assessment.benign_criteria.find { |c| c.code == "BA1" }
    expect(ba1.strength).to eq(:very_strong)
    expect(ba1.why).to include("gnomAD filtering allele frequency 0.0021 >= 0.001", "specification for MYH7")
    expect(assessment.specification["cut_offs"]["BA1"]).to include("threshold" => 0.001, "basis" => "faf")
    expect(assessment.classification).to eq(:benign)
  end

  it "reads BS1 as the band below BA1" do
    uncommon = payload("gnomad_exome_all" => 0.0004, "gnomad_exome_faf95_max" => 0.0003, "gnomad_exome_filter" => "PASS")

    assessment = described_class.assess(uncommon, specification: myh7)

    expect(assessment.benign_codes).to eq(%w[BS1])
    expect(assessment.benign_criteria.first.why).to include("0.0003 >= 0.0001")
  end

  # ClinGen exempts established pathogenic alleles from BA1, and panels exempt
  # founder alleles in prose: on the eRepo benchmark a lower cut-off put GAA's
  # intron 1 allele and HBB, SGCA and CAPN3 founder variants on the benign side.
  it "withholds a panel's BA1 or BS1 from an allele ClinVar holds pathogenic at two stars or more" do
    founder = payload("gnomad_exome_all" => 0.003, "gnomad_exome_faf95_max" => 0.0021, "gnomad_exome_filter" => "PASS",
                      "clinvar_clnsig" => "Pathogenic", "clinvar_review_stars" => 2)

    assessment = described_class.assess(founder, specification: myh7)

    expect(assessment.benign_codes).to be_empty
    expect(assessment.not_evaluated["BA1"]).to include("ClinVar holds this allele Pathogenic at 2 review stars",
                                                       "founder variants")
  end

  it "leaves a cut-off the panel states on a measure gnomAD does not publish at EUGLID's default, and says so" do
    rare = payload("gnomad_exome_all" => 0.00002, "gnomad_exome_filter" => "PASS")

    assessment = described_class.assess(rare, specification: myh7)

    expect(assessment.codes).to include("PM2")
    expect(assessment.criteria.find { |c| c.code == "PM2" }.why).to include("below 0.0001")
    expect(assessment.specification["unread"]["PM2"]).to include("upper bound")
  end

  it "uses the panel's PM2 cut-off and strength where it states them" do
    rare = payload("gene_symbol" => "GAA", "gnomad_exome_all" => 0.0005, "gnomad_exome_filter" => "PASS")
    expect(described_class.assess(rare).codes).not_to include("PM2")

    pm2 = described_class.assess(rare, specification: gaa).criteria.find { |c| c.code == "PM2" }

    expect(pm2.strength).to eq(:moderate)
    expect(pm2.why).to include("0.0005 < 0.001", "the panel's further conditions are not checked")
  end

  it "assesses exactly as before without a specification" do
    nonsense = payload("effect" => "stopgain", **haploinsufficient)

    assessment = described_class.assess(nonsense)

    expect(assessment.specification).to be_nil
    expect(assessment.to_payload).not_to have_key("acmg_specification")
  end
end
