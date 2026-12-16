require "rails_helper"

# The call-confidence verdict: each threshold is slivar's or GATK's, and the
# verdict is the user's rule of 2026-12-07.
RSpec.describe CallConfidence do
  def person(role, zygosity, ref, alt, gq: 60, sex: nil, depth: nil)
    CallConfidence::Person.new(role: role, name: role.upcase, sex: sex, zygosity: zygosity, gq: gq,
                               ref: ref, alt: alt, depth: depth || ([ ref, alt ].compact.sum if ref || alt))
  end

  let(:clean_trio) do
    [ person(Sample::PROBAND, VariantCall::HET, 20, 19), person(Sample::MOTHER, VariantCall::HOM_REF, 41, 0),
      person(Sample::FATHER, VariantCall::HOM_REF, 54, 0) ]
  end

  def judge(people: clean_trio, site: { filter_status: "PASS" }, context: {}, inheritance: RunVariant::DE_NOVO,
            variant_class: Allele::SNV, ref: "C", alt: "T", chrom: "chr20", recurrence: nil)
    described_class.judge(variant_class:, ref:, alt:, chrom:, inheritance:, people:, site:, context:, recurrence:)
  end

  def codes(result) = result["flags"].map { |flag| flag["code"] }

  # The public example's planted KCNQ2 variant: the child 21/19, the parents
  # 41/0 and 54/0, GQ 99 (docs/VARIANT_PIPELINE.md, §9bp).
  it "calls a clean de novo solid" do
    result = judge

    expect(result["verdict"]).to eq("solid")
    expect(result["flags"]).to be_empty
    expect(result["people"].first).to include("role" => "proband", "ref" => 20, "alt" => 19, "balance" => 0.487)
  end

  it "asks for the reads when only the person's reads are off" do
    result = judge(people: [ person(Sample::PROBAND, VariantCall::HET, 27, 3), *clean_trio.drop(1) ])

    expect(result["verdict"]).to eq("check_reads")
    expect(codes(result)).to eq([ "proband_low_balance" ])
    expect(result["flags"].first["text"]).to include("Only 10% of the proband's reads")
  end

  it "asks for the reads when only the site is off" do
    result = judge(site: { filter_status: "PASS", qd: 0.6, mq: 60.0 })

    expect(result["verdict"]).to eq("check_reads")
    expect(result["flags"].sole).to include("group" => "site", "code" => "qd")
    expect(result["flags"].sole["text"]).to include("0.6", "below GATK's hard-filter limit of 2.0 for SNVs")
  end

  # The private trios' false P/LP calls: QD 0.4-0.7 with a thin child allele.
  it "calls it a likely artifact when both the reads and the site are off" do
    result = judge(people: [ person(Sample::PROBAND, VariantCall::HET, 30, 4), *clean_trio.drop(1) ],
                   site: { filter_status: "PASS", qd: 0.5 })

    expect(result["verdict"]).to eq("likely_artifact")
  end

  it "reads a parent's alt reads with slivar's limits" do
    one = judge(people: [ clean_trio[0], person(Sample::MOTHER, VariantCall::HOM_REF, 60, 1), clean_trio[2] ])
    two = judge(people: [ clean_trio[0], person(Sample::MOTHER, VariantCall::HOM_REF, 40, 1),
                          person(Sample::FATHER, VariantCall::HOM_REF, 40, 1) ])

    # 1 of 61 is under 2% and under 2 alt reads: what slivar's denovo() allows.
    expect(one["verdict"]).to eq("solid")
    expect(codes(two)).to contain_exactly("mother_alt_reads", "father_alt_reads", "parents_alt_reads")
    expect(two["verdict"]).to eq("check_reads")
  end

  it "reads a parent's reference block as all reference, as GATK does" do
    block = person(Sample::FATHER, VariantCall::HOM_REF, nil, nil, depth: 28)
    result = judge(people: [ clean_trio[0], clean_trio[1], block ])

    expect(result["verdict"]).to eq("solid")
    expect(result["people"].last).to include("ref" => 28, "alt" => 0, "reference_block" => true)
  end

  it "checks the parents only for a de novo call" do
    noisy_mother = [ clean_trio[0], person(Sample::MOTHER, VariantCall::HET, 10, 10), clean_trio[2] ]

    expect(judge(people: noisy_mother, inheritance: RunVariant::MATERNAL)["verdict"]).to eq("solid")
  end

  it "uses the indel limits for an indel and skips metrics the caller did not write" do
    indel = judge(variant_class: Allele::DEL, ref: "CA", alt: "C", site: { filter_status: "PASS", fs: 120.0, sor: 4.0 })
    dragen = judge(site: { filter_status: "PASS", mq: 60.0, qd: nil, fs: nil })

    expect(indel["verdict"]).to eq("solid")   # FS 120 and SOR 4 are under the indel limits (200, 10)
    expect(dragen["verdict"]).to eq("solid")
  end

  it "flags VQSR's own reading and GIAB's difficult regions as site checks" do
    result = judge(site: { filter_status: "PASS", vqslod: -1.5, negative_train_site: true },
                   context: { "in_giab_difficult" => true })

    expect(codes(result)).to eq(%w[vqslod negative_train_site giab_difficult])
    expect(result["verdict"]).to eq("check_reads")
  end

  it "holds a son's X de novo to x_denovo's balance and genotype quality" do
    son = person(Sample::PROBAND, VariantCall::HEMI, 9, 3, gq: 12, sex: "male")
    result = judge(chrom: "chrX", people: [ son, *clean_trio.drop(1) ])

    expect(codes(result)).to eq([ "proband_low_balance" ])   # 25% <= 30%; GQ 12 meets the son's 10
  end

  it "makes a recurrent de novo a likely artifact on its own, when recurrence was counted" do
    expect(judge(recurrence: 2)["verdict"]).to eq("likely_artifact")
    expect(judge(recurrence: 2)["flags"].sole["text"]).to include("2 other runs")
    expect(judge(recurrence: 0)["verdict"]).to eq("solid")
    expect(judge(recurrence: nil)["recurrence"]).to be_nil
    expect(judge(recurrence: 3, inheritance: RunVariant::MATERNAL)["verdict"]).to eq("solid")
  end

  it "judges only small variants away from chrM" do
    expect(judge(variant_class: Allele::CNV, ref: "N", alt: "<DEL>")).to be_nil
    # A structural caller's calls: classed DEL or INS, with no allele depths.
    expect(judge(variant_class: Allele::DEL, ref: "N", alt: "<DEL>")).to be_nil
    expect(judge(variant_class: Allele::INS, ref: "A", alt: "<INS>")).to be_nil
    expect(judge(variant_class: Allele::INS, ref: "A", alt: "A]chr2:500]")).to be_nil
    expect(judge(variant_class: Allele::DEL, ref: "A" * 60, alt: "A")).to be_nil
    expect(judge(chrom: "chrM")).to be_nil
  end
end
