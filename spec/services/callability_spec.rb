require "rails_helper"

# PM2 and the difference between "rare" and "nobody could call it here" (E6).
#
# Absence from gnomAD is evidence of rarity only where gnomAD could see the site.
# The suggester already approximated this with the UCSC mappability tracks — can
# anyone align reads here — and this is the exact measurement for gnomAD itself:
# how many of its own samples it actually genotyped at the position.
RSpec.describe "gnomAD callability and PM2" do
  def payload(**overrides)
    {
      "typeseq" => "exonic", "effect" => "nonsynonymous SNV", "gene_symbol" => "SCN2A",
      "gnomad_exome_all" => nil, "gnomad_genome_all" => nil,
      "gnomad_exome_nhomalt" => 0, "gnomad_genome_nhomalt" => 0
    }.merge(overrides.transform_keys(&:to_s))
  end

  it "asserts PM2 where the site was well covered and the allele absent" do
    assessment = AcmgEvidence.assess(payload("gnomad_site_well_covered" => true,
                                             "gnomad_callable_fraction" => 0.98))

    expect(assessment.codes).to include("PM2")
  end

  # The failure this exists to prevent. A site the callset barely reached reports
  # AF 0 because almost nobody was genotyped there, and reading that as rarity
  # turns a variant nobody could have called into supporting evidence.
  it "withholds PM2 where gnomAD genotyped almost nobody, and says the share" do
    assessment = AcmgEvidence.assess(payload("gnomad_site_well_covered" => false,
                                             "gnomad_callable_fraction" => 0.02))

    expect(assessment.codes).not_to include("PM2")
    expect(assessment.not_evaluated["PM2"]).to include("2.0% of")
    expect(assessment.not_evaluated["PM2"]).to include(AcmgEvidence::PM2_UNMAPPABLE)
  end

  # Two different facts a reviewer acts on differently: a position outside the
  # capture region was never targeted; one inside it that still reached few
  # samples is a sequencing problem.
  it "distinguishes a site that was never targeted from one that failed" do
    untargeted = AcmgEvidence.assess(payload("gnomad_site_well_covered" => false,
                                             "gnomad_callable_fraction" => 0.0,
                                             "gnomad_outside_capture_region" => true))

    expect(untargeted.not_evaluated["PM2"]).to include("capture regions")
    expect(untargeted.not_evaluated["PM2"]).to include("not targeted rather than what is rare")
  end

  # Three states. A run where the source never ran must not look like a site that
  # was measured and found well covered.
  it "leaves PM2 alone when callability was never measured" do
    assessment = AcmgEvidence.assess(payload)

    expect(assessment.codes).to include("PM2")
    expect(assessment.not_evaluated).not_to have_key("PM2")
  end

  # They disagree usefully: a site can be perfectly mappable and still poorly
  # covered by one capture kit, so the exact measurement is checked as well as the
  # heuristic rather than instead of it.
  it "keeps the mappability heuristic as a separate gate" do
    in_segdup = AcmgEvidence.assess(payload("in_segmental_duplication" => true,
                                            "gnomad_site_well_covered" => true))

    expect(in_segdup.codes).not_to include("PM2")
    expect(in_segdup.not_evaluated["PM2"]).to include("segmental duplication")
  end
end
