require "rails_helper"

# `first_pass_ordinal` counts within a cascade, and a run can carry two: a
# sequence one and a copy-number one. Ordinal 2 of each is a different pass over
# different rows, so an ordinal on its own names neither — and the union of the
# two looks exactly like a legitimate answer, which is what made this worth
# fixing rather than noting.
RSpec.describe "RunVariant.in_pass" do
  let(:run) do
    job = Job.create!(job_type: :vcf_file, status: :completed)
    AnalysisRun.create!(job: job, assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
                        annotation_provider: AnalysisRun::PROVIDER_NATIVE,
                        study_design: AnalysisRun::SINGLETON)
  end

  def surfaced(pos:, ordinal:, template:)
    hash = Allele.canonical_hash(assembly_accession: run.assembly_accession,
      chromosome_accession: "NC_000001.11", pos: pos, ref: "A", alt: "G")
    allele = Allele.create!(assembly_accession: run.assembly_accession,
      chromosome_accession: "NC_000001.11", chrom_label: "chr1", pos: pos, end_pos: pos,
      ref: "A", alt: "G", allele_hash: hash, variant_class: Allele::SNV)
    RunVariant.create!(analysis_run: run, allele: allele,
                       first_pass_ordinal: ordinal, first_pass_template: template)
  end

  before do
    surfaced(pos: 100, ordinal: 1, template: FilterTemplates::DEFAULT)
    surfaced(pos: 200, ordinal: 2, template: FilterTemplates::DEFAULT)
    surfaced(pos: 300, ordinal: 3, template: FilterTemplates::DEFAULT)
    surfaced(pos: 400, ordinal: 1, template: FilterTemplates::CNV)
    surfaced(pos: 500, ordinal: 2, template: FilterTemplates::CNV)
  end

  def positions(scope) = scope.joins(:allele).order("alleles.pos").pluck("alleles.pos")

  it "counts ordinals within the named cascade only" do
    expect(positions(run.run_variants.in_pass(2, FilterTemplates::DEFAULT))).to eq([ 100, 200 ])
    expect(positions(run.run_variants.in_pass(2, FilterTemplates::CNV))).to eq([ 400, 500 ])
  end

  it "never unions the two cascades" do
    both = positions(run.run_variants.in_pass(2, FilterTemplates::DEFAULT)) +
           positions(run.run_variants.in_pass(2, FilterTemplates::CNV))

    # The old behaviour returned all four from one call, and four is a plausible
    # count for "passes 1 and 2" on a run with two cascades.
    expect(both.size).to eq(4)
    expect(positions(run.run_variants.in_pass(2, FilterTemplates::DEFAULT)).size).to eq(2)
  end

  it "still stacks earlier passes, which is what <= is for" do
    expect(positions(run.run_variants.in_pass(3, FilterTemplates::DEFAULT)))
      .to eq([ 100, 200, 300 ])
  end

  it "returns nothing for a cascade the run never ran" do
    expect(run.run_variants.in_pass(3, "newgs_snv")).to be_empty
  end

  it "requires a template rather than defaulting to one" do
    # The signature is the fix. A caller that has not decided which cascade it
    # means cannot express the question at all.
    expect { run.run_variants.in_pass(2) }.to raise_error(ArgumentError)
  end
end
