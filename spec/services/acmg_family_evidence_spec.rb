require "rails_helper"

# The four ACMG criteria that read the family (2026-11-17): PM3 and BP2 from the
# second variant of a pair and its phase, PP1 and BS4 from who is affected and
# carries it. RunFamily gathers the context; AcmgEvidence reads it.
RSpec.describe "ACMG evidence from the family" do
  def payload(modes: [ "Autosomal recessive" ], **overrides)
    { "typeseq" => "exonic", "effect" => "nonsynonymous SNV", "gene_symbol" => "CFTR",
      "gnomad_exome_all" => nil, "gnomad_genome_all" => nil,
      "gene_evidence" => { "gencc" => { "classifications" => [ "Definitive" ], "inheritance" => modes } } }
      .merge(overrides.transform_keys(&:to_s))
  end

  def family(partners: [], cis: [], carriers: [], noncarriers: [], uncalled: [])
    { "partners" => partners, "cis_pathogenic" => cis,
      "relatives" => { "affected_carriers" => carriers, "affected_noncarriers" => noncarriers, "affected_uncalled" => uncalled } }
  end

  def partner(clinvar, status: RunVariant::COMP_HET_TRANS_CONFIRMED, stars: 2)
    { "status" => status, "clinvar" => clinvar, "stars" => stars, "gene" => "CFTR" }
  end

  def assess(payload, **options) = AcmgEvidence.assess(payload, **options)
  def criterion(assessment, code) = (assessment.criteria + assessment.benign_criteria).find { |c| c.code == code }

  describe "PM3" do
    it "is moderate in trans with a pathogenic variant, supporting with a likely pathogenic one" do
      with_p = assess(payload, family: family(partners: [ partner("Pathogenic") ]))
      with_lp = assess(payload, family: family(partners: [ partner("Likely_pathogenic", status: RunVariant::COMP_HET_TRANS_PHASED) ]))

      expect(criterion(with_p, "PM3")).to have_attributes(strength: :moderate)
      expect(criterion(with_p, "PM3").why).to include("by the parents' genotypes", "1.0 point(s)")
      expect(criterion(with_lp, "PM3")).to have_attributes(strength: :supporting)
      expect(criterion(with_lp, "PM3").why).to include("read-backed phasing")
    end

    it "is supporting for a homozygote" do
      assessment = assess(payload, inheritance: RunVariant::HOM_RECESSIVE, family: family)

      expect(criterion(assessment, "PM3")).to have_attributes(strength: :supporting)
    end

    it "does not count an unphased pair, a partner below the review bar, or a dominant gene, and says which" do
      unphased = assess(payload, family: family(partners: [ partner("Pathogenic", status: RunVariant::COMP_HET_UNPHASED) ]))
      unreviewed = assess(payload, family: family(partners: [ partner("Pathogenic", stars: 0) ]))
      dominant = assess(payload(modes: [ "Autosomal dominant" ]), family: family(partners: [ partner("Pathogenic") ]))

      expect(unphased.not_evaluated["PM3"]).to include("not established")
      expect(unreviewed.not_evaluated["PM3"]).to include("not pathogenic or likely pathogenic in ClinVar")
      expect(dominant.not_evaluated["PM3"]).to include("recessive disorders", "dominant")
      [ unphased, unreviewed, dominant ].each { |a| expect(a.codes).not_to include("PM3") }
    end

    it "keeps the old reason when no family was supplied" do
      expect(assess(payload).not_evaluated["PM3"]).to eq(AcmgEvidence::FAMILY_GAPS["PM3"])
    end

    it "reads combined and X-linked modes" do
      combined = assess(payload(modes: [ "AD/AR" ]), family: family(partners: [ partner("Pathogenic") ]))
      hemizygous = assess(payload(modes: [ "monoallelic_X_hemizygous" ]), family: family(partners: [ partner("Pathogenic") ]))

      expect(combined.codes).to include("PM3")
      expect(hemizygous.codes).to include("PM3")
    end
  end

  describe "BP2" do
    it "fires in cis with a pathogenic variant, whatever the mode" do
      cis = { "clinvar" => "Pathogenic", "stars" => 3, "gene" => "CFTR", "parent" => "mother" }

      assessment = assess(payload, family: family(cis: [ cis ]))

      expect(criterion(assessment, "BP2").why).to include("in cis", "both inherited from the mother")
    end

    it "fires in trans with a pathogenic variant only in a gene recorded as dominant only" do
      dominant = assess(payload(modes: [ "Autosomal dominant" ]), family: family(partners: [ partner("Pathogenic") ]))
      both = assess(payload(modes: [ "Autosomal dominant", "Autosomal recessive" ]), family: family(partners: [ partner("Pathogenic") ]))

      expect(criterion(dominant, "BP2").why).to include("dominant only", "penetrant is not checked")
      expect(both.benign_codes).not_to include("BP2")
      expect(criterion(both, "BP2")).to be_nil
    end
  end

  # The family check (FamilyCheck): a declared parent who is not the proband's
  # withholds every criterion that rests on the parents, with the reason; a
  # relative who is not related as declared is left out of segregation.
  describe "when the family check fails" do
    let(:why) { "the declared father is not related to the proband (somalier relatedness 0.012)" }
    let(:parentage) { { "parents" => { "father" => why }, "relatives" => { "dad" => why } } }

    def checked(**options) = family(**options).merge("parentage" => parentage)

    it "withholds PS2 and PM6, naming the relationship that failed" do
      de_novo = assess(payload("phenotype_match" => nil), inheritance: "de_novo", family: checked)
      unconfirmed = assess(payload("phenotype_match" => nil), inheritance: "de_novo_unconfirmed", family: checked)

      expect(de_novo.codes).not_to include("PS2")
      expect(de_novo.not_evaluated["PS2"]).to include("both parents being the proband's", why)
      expect(unconfirmed.not_evaluated["PM6"]).to include(why)
    end

    it "keeps read-backed phase for PM3 and drops phase and origin taken from the parents" do
      phased = assess(payload, family: checked(partners: [ partner("Pathogenic", status: RunVariant::COMP_HET_TRANS_PHASED) ]))
      from_parents = assess(payload, family: checked(partners: [ partner("Pathogenic") ]))
      homozygote = assess(payload, inheritance: RunVariant::HOM_RECESSIVE, family: checked)

      expect(criterion(phased, "PM3")).to be_present
      expect(from_parents.codes).not_to include("PM3")
      expect(from_parents.not_evaluated["PM3"]).to include("family check found", why)
      expect(homozygote.codes).not_to include("PM3")
    end

    it "does not count a relative the check found unrelated towards PP1 or BS4" do
      assessment = assess(payload, family: checked(noncarriers: [ "dad" ], carriers: %w[a b c]))

      expect(assessment.benign_codes).not_to include("BS4")
      expect(criterion(assessment, "PP1")).to have_attributes(strength: :supporting)
    end
  end

  describe "PP1 and BS4" do
    it "counts affected carriers at Jarvik and Browning's thresholds" do
      two = assess(payload, family: family(carriers: %w[sib1 sib2]))
      three = assess(payload, family: family(carriers: %w[sib1 sib2 aunt]))
      seven = assess(payload, family: family(carriers: (1..7).map { |n| "r#{n}" }))

      expect(two.codes).not_to include("PP1")
      expect(two.not_evaluated["PP1"]).to include("carried by 2 affected relative(s)")
      expect(criterion(three, "PP1")).to have_attributes(strength: :supporting)
      expect(criterion(seven, "PP1")).to have_attributes(strength: :strong)
    end

    it "is strong benign evidence when an affected relative is confidently not a carrier, and then PP1 is withheld" do
      assessment = assess(payload, family: family(carriers: %w[sib1 sib2 sib3], noncarriers: %w[sib4]))

      expect(criterion(assessment, "BS4")).to have_attributes(strength: :strong)
      expect(criterion(assessment, "BS4").why).to include("sib4", "phenocopy")
      expect(assessment.not_evaluated["PP1"]).to include("does not co-segregate")
    end

    it "says there is nobody to count in a trio of unaffected parents, and ignores a no-call" do
      trio = assess(payload, family: family)
      uncalled = assess(payload, family: family(uncalled: %w[sib1]))

      expect(trio.not_evaluated["PP1"]).to include("no affected relative in this run")
      expect(trio.not_evaluated["BS4"]).to include("no affected relative in this run")
      expect(uncalled.all_codes).not_to include("BS4")
    end
  end
end

RSpec.describe RunFamily do
  let(:job) { Job.create!(job_type: :vcf_file, status: :completed) }
  let(:run) do
    AnalysisRun.create!(job: job, assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
                        annotation_provider: AnalysisRun::PROVIDER_NATIVE, study_design: AnalysisRun::TRIO)
  end
  let!(:proband) { run.samples.create!(name: "kid", ordinal: 0, pedigree_role: Sample::PROBAND, affected: true) }
  let!(:mother) { run.samples.create!(name: "mum", ordinal: 1, pedigree_role: Sample::MOTHER, affected: false) }
  let!(:sister) { run.samples.create!(name: "sis", ordinal: 2, pedigree_role: Sample::SIBLING, affected: true) }
  let!(:brother) { run.samples.create!(name: "bro", ordinal: 3, pedigree_role: Sample::SIBLING, affected: true) }

  def plant(pos, payload, inheritance: nil, group: nil, status: nil, surfaced: true)
    hash = Allele.canonical_hash(assembly_accession: run.assembly_accession, chromosome_accession: "NC_000007.14",
                                 pos: pos, ref: "A", alt: "G")
    allele = Allele.create!(assembly_accession: run.assembly_accession, chromosome_accession: "NC_000007.14",
                            chrom_label: "chr7", pos: pos, end_pos: pos, ref: "A", alt: "G", allele_hash: hash,
                            variant_class: Allele::SNV)
    RunVariant.create!(analysis_run: run, allele: allele, inheritance: inheritance, comp_het_group: group,
                       comp_het_status: status, first_pass_ordinal: surfaced ? 1 : nil,
                       first_pass_template: FilterTemplates::DEFAULT)
    AlleleAnnotation.create!(allele: allele, analysis_run: run, source_key: AlleleAnnotation::NATIVE_SOURCE, payload: payload)
    allele
  end

  def call(allele, sample, zygosity, depth: 30, gq: 50)
    VariantCall.create!(analysis_run: run, allele: allele, sample: sample, zygosity: zygosity, depth: depth,
                        genotype_quality: gq)
  end

  def record(allele) = Struct.new(:allele_id, :run_comp_het_group).new(allele.id, RunVariant.find_by!(allele: allele).comp_het_group)

  before do
    run.analysis_passes.create!(filter_set: FilterSet.create!(name: "t", version: 1, definition: { "all" => [] }),
                                ordinal: 1, variant_count: 1, new_variant_count: 1)
  end

  it "gathers the pair's partner, same-parent pathogenic variants, and the affected relatives' calls" do
    first = plant(100, { "gene_symbol" => "CFTR" }, inheritance: RunVariant::MATERNAL, group: "g1",
                  status: RunVariant::COMP_HET_TRANS_CONFIRMED)
    second = plant(200, { "gene_symbol" => "CFTR", "clinvar_germline_classification" => "Pathogenic",
                          "clinvar_review_stars" => 3 }, inheritance: RunVariant::PATERNAL, group: "g1",
                   status: RunVariant::COMP_HET_TRANS_CONFIRMED)
    plant(300, { "gene_symbol" => "CFTR", "clinvar_clnsig" => "Likely_pathogenic", "clinvar_review_stars" => 2 },
          inheritance: RunVariant::MATERNAL)
    call(first, sister, VariantCall::HET)
    call(first, brother, VariantCall::HOM_REF, depth: 4)

    context = described_class.new(run).contexts_for([ record(first), record(second) ])[first.id]

    expect(context["partners"]).to contain_exactly(include("allele_id" => second.id, "clinvar" => "Pathogenic", "stars" => 3,
                                                           "status" => "trans_confirmed"))
    expect(context["cis_pathogenic"]).to contain_exactly(include("clinvar" => "Likely_pathogenic", "parent" => "mother"))
    # The brother's reference call is too shallow to count as absence.
    expect(context["relatives"]).to eq("affected_carriers" => [ "sis" ], "affected_noncarriers" => [],
                                       "affected_uncalled" => [ "bro" ])
  end

  it "counts a confident reference call in an affected relative as not carrying it" do
    allele = plant(100, { "gene_symbol" => "SCN1A" }, inheritance: RunVariant::DE_NOVO)
    call(allele, sister, VariantCall::HOM_REF, depth: 25, gq: 60)

    context = described_class.new(run).contexts_for([ record(allele) ])[allele.id]

    expect(context["relatives"]["affected_noncarriers"]).to eq([ "sis" ])
    expect(context["relatives"]["affected_uncalled"]).to eq([ "bro" ])
  end
end
