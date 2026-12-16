require "rails_helper"

# The inheritance truth table is the highest-risk logic in the variant pipeline: a
# wrong label here is a false de novo (or a missed one) in a clinical context. These
# cases are hand-built genotype combinations, one per branch, with the no-call guard
# exercised explicitly — a variant where a parent is a no-call must degrade, never
# be treated as hom-ref. Mirrors the "truth table" + "no-call trap" the plan mandates.
RSpec.describe InheritanceDeriver do
  # A confident hom-ref clears the guard; a shallow/low-GQ one does not.
  CONFIDENT_HOM_REF = { z: VariantCall::HOM_REF, gt: "0/0", dp: 30, gq: 50 }.freeze
  LOWQ_HOM_REF      = { z: VariantCall::HOM_REF, gt: "0/0", dp: 3,  gq: 8  }.freeze
  HET               = { z: VariantCall::HET,     gt: "0/1", dp: 30, gq: 50 }.freeze
  HOM_ALT           = { z: VariantCall::HOM_ALT, gt: "1/1", dp: 30, gq: 50 }.freeze
  HEMI              = { z: VariantCall::HEMI,     gt: "1",   dp: 30, gq: 50 }.freeze
  # A parent's no-call that normalization read as reference: their own copy-number
  # file covers the child's whole event with a copy-neutral segment. No DP or GQ.
  SEGMENT_HOM_REF   = { z: VariantCall::HOM_REF, gt: "0/0", dp: nil, gq: nil, ref_segment: true }.freeze
  BARE_HOM_REF      = { z: VariantCall::HOM_REF, gt: "0/0", dp: nil, gq: nil }.freeze
  # nil == no VariantCall row emitted == a ./. no-call (the merge fills these).
  NO_CALL           = nil

  def build_run(design:, roles:)
    job = Job.create!(job_type: :vcf_file, status: :running)
    run = AnalysisRun.create!(
      job: job, assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
      annotation_provider: AnalysisRun::PROVIDER_NATIVE, study_design: design, joint_called: false
    )
    samples = roles.each_with_index.to_h do |(name, role), i|
      [ name, run.samples.create!(name: name.to_s, ordinal: i, pedigree_role: role) ]
    end
    [ run, samples ]
  end

  # Plant one allele + its per-sample calls; `calls` maps a sample to a genotype spec
  # (or NO_CALL to emit no row). Returns the derived inheritance label after derive!.
  def label_for(run, samples, calls:, chrom: "chr1", accession: "NC_000001.11", pos: 1000, alt: "G")
    ref = "A"
    hash = Allele.canonical_hash(
      assembly_accession: run.assembly_accession, chromosome_accession: accession,
      pos: pos, ref: ref, alt: alt
    )
    allele = Allele.create!(
      assembly_accession: run.assembly_accession, chromosome_accession: accession,
      chrom_label: chrom, pos: pos, end_pos: pos, ref: ref, alt: alt,
      allele_hash: hash, variant_class: Allele::SNV
    )
    RunVariant.create!(analysis_run: run, allele: allele)
    calls.each do |name, spec|
      next if spec.nil?
      VariantCall.create!(
        analysis_run: run, sample: samples.fetch(name), allele: allele,
        zygosity: spec[:z], genotype: spec[:gt], depth: spec[:dp], genotype_quality: spec[:gq],
        format_fields: spec[:ref_segment] ? { "EUGLID_REF" => 1 } : {}
      )
    end
    described_class.new(run).derive!
    RunVariant.find_by!(analysis_run: run, allele: allele).inheritance
  end

  describe "trio" do
    let(:built) { build_run(design: AnalysisRun::TRIO, roles: { pro: Sample::PROBAND, mom: Sample::MOTHER, dad: Sample::FATHER }) }
    let(:run)     { built[0] }
    let(:samples) { built[1] }

    it "calls de_novo when the proband carries and BOTH parents are confident hom-ref" do
      expect(label_for(run, samples, pos: 1001, calls: { pro: HET, mom: CONFIDENT_HOM_REF, dad: CONFIDENT_HOM_REF }))
        .to eq(RunVariant::DE_NOVO)
    end

    it "degrades to de_novo_unconfirmed when a parent is a no-call (the no-call trap)" do
      expect(label_for(run, samples, pos: 1002, calls: { pro: HET, mom: NO_CALL, dad: CONFIDENT_HOM_REF }))
        .to eq(RunVariant::DE_NOVO_UNCONFIRMED)
    end

    it "degrades to de_novo_unconfirmed when a parent's hom-ref is shallow/low-GQ" do
      expect(label_for(run, samples, pos: 1003, calls: { pro: HET, mom: LOWQ_HOM_REF, dad: CONFIDENT_HOM_REF }))
        .to eq(RunVariant::DE_NOVO_UNCONFIRMED)
    end

    # The NeWGS CELF4 check (3 December): a DRAGEN copy-number de novo read
    # unconfirmed because the parents' files hold the region only as reference
    # blocks. A segment-backed reference call clears the guard; a bare 0/0 with
    # no depth, quality or segment still does not.
    it "calls de_novo when the parents' copy-number files call the region reference" do
      expect(label_for(run, samples, pos: 1010, calls: { pro: HET, mom: SEGMENT_HOM_REF, dad: SEGMENT_HOM_REF }))
        .to eq(RunVariant::DE_NOVO)
      expect(label_for(run, samples, pos: 1011, calls: { pro: HET, mom: BARE_HOM_REF, dad: SEGMENT_HOM_REF }))
        .to eq(RunVariant::DE_NOVO_UNCONFIRMED)
    end

    it "labels at ingest the same way, from the flag on the call" do
      deriver = described_class.new(run)
      plan = deriver.plan
      pro, mom, dad = samples.values_at(:pro, :mom, :dad).map(&:id)
      calls = { pro => described_class::Call.new(VariantCall::HET, 30, 50, false),
                mom => described_class::Call.new(VariantCall::HOM_REF, nil, nil, true),
                dad => described_class::Call.new(VariantCall::HOM_REF, nil, nil, true) }

      expect(deriver.label(plan, calls, "chr18")).to eq(RunVariant::DE_NOVO)
      calls[dad] = described_class::Call.new(VariantCall::HOM_REF, nil, nil, false)
      expect(deriver.label(plan, calls, "chr18")).to eq(RunVariant::DE_NOVO_UNCONFIRMED)
    end

    it "calls maternal when the mother carries and the father is a proven hom-ref" do
      expect(label_for(run, samples, pos: 1004, calls: { pro: HET, mom: HET, dad: CONFIDENT_HOM_REF }))
        .to eq(RunVariant::MATERNAL)
    end

    it "calls paternal when the father carries and the mother is a proven hom-ref" do
      expect(label_for(run, samples, pos: 1005, calls: { pro: HET, mom: CONFIDENT_HOM_REF, dad: HET }))
        .to eq(RunVariant::PATERNAL)
    end

    it "calls hom_recessive when the proband is hom-alt and both parents carry" do
      expect(label_for(run, samples, pos: 1006, calls: { pro: HOM_ALT, mom: HET, dad: HET }))
        .to eq(RunVariant::HOM_RECESSIVE)
    end

    it "calls inherited (parent-of-origin ambiguous) when the non-carrying parent is a no-call" do
      expect(label_for(run, samples, pos: 1007, calls: { pro: HET, mom: HET, dad: NO_CALL }))
        .to eq(RunVariant::INHERITED)
    end

    it "calls inherited when both parents carry a heterozygous proband allele" do
      expect(label_for(run, samples, pos: 1008, calls: { pro: HET, mom: HET, dad: HET }))
        .to eq(RunVariant::INHERITED)
    end

    it "calls x_linked for a hemizygous proband on chrX whose mother carries" do
      expect(label_for(run, samples, pos: 1009, chrom: "chrX", accession: "NC_000023.11",
                       calls: { pro: HEMI, mom: HET, dad: NO_CALL }))
        .to eq(RunVariant::X_LINKED)
    end

    it "leaves inheritance nil when the proband does not carry the allele" do
      expect(label_for(run, samples, pos: 1010, calls: { pro: CONFIDENT_HOM_REF, mom: HET, dad: HET }))
        .to be_nil
    end
  end

  describe "duo" do
    let(:built) { build_run(design: AnalysisRun::DUO, roles: { pro: Sample::PROBAND, mom: Sample::MOTHER }) }
    let(:run)     { built[0] }
    let(:samples) { built[1] }

    it "calls inherited_from_tested_parent when the tested parent carries" do
      expect(label_for(run, samples, pos: 2001, calls: { pro: HET, mom: HET }))
        .to eq(RunVariant::FROM_TESTED_PARENT)
    end

    it "NEVER calls de_novo — a hom-ref tested parent yields not_from_tested_parent" do
      # The allele could still come from the untested parent; collapsing that into
      # de_novo is a false positive the duo path must refuse.
      expect(label_for(run, samples, pos: 2002, calls: { pro: HET, mom: CONFIDENT_HOM_REF }))
        .to eq(RunVariant::NOT_FROM_TESTED_PARENT)
    end
  end

  describe "singleton" do
    let(:built) { build_run(design: AnalysisRun::SINGLETON, roles: { pro: Sample::PROBAND }) }
    let(:run)     { built[0] }
    let(:samples) { built[1] }

    it "derives no inheritance (never de_novo) for a lone proband" do
      expect(label_for(run, samples, pos: 3001, calls: { pro: HET })).to be_nil
    end
  end

  it "returns a per-label tally of what it wrote" do
    run, samples = build_run(design: AnalysisRun::TRIO, roles: { pro: Sample::PROBAND, mom: Sample::MOTHER, dad: Sample::FATHER })
    label_for(run, samples, pos: 4001, calls: { pro: HET, mom: CONFIDENT_HOM_REF, dad: CONFIDENT_HOM_REF })  # de_novo
    label_for(run, samples, pos: 4002, calls: { pro: HET, mom: HET, dad: CONFIDENT_HOM_REF })                # maternal
    tally = described_class.new(run).derive!
    expect(tally).to eq(RunVariant::DE_NOVO => 1, RunVariant::MATERNAL => 1)
  end
end
