require "rails_helper"

# The stage that writes each candidate's call-confidence verdict.
RSpec.describe CallConfidenceRunAnnotator do
  let(:owner) { "user-1" }
  let(:job) { Job.create!(job_type: :vcf_file, status: :completed, user_id: owner) }
  let(:run) { trio_run(job, %w[KID MOM DAD]) }

  def trio_run(job, names)
    AnalysisRun.create!(job: job, assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
                        annotation_provider: AnalysisRun::PROVIDER_NATIVE, study_design: AnalysisRun::TRIO).tap do |r|
      r.samples.create!(name: names[0], ordinal: 0, pedigree_role: Sample::PROBAND, sex: "female")
      r.samples.create!(name: names[1], ordinal: 1, pedigree_role: Sample::MOTHER, sex: "female")
      r.samples.create!(name: names[2], ordinal: 2, pedigree_role: Sample::FATHER, sex: "male")
      r.analysis_passes.create!(filter_set: filter_set, ordinal: 1, variant_count: 1, new_variant_count: 1)
    end
  end

  def filter_set
    @filter_set ||= FilterSet.create!(name: "t", version: 1, definition: { "all" => [] })
  end

  def allele(pos, ref: "C", alt: "T")
    Allele.find_or_create_by!(allele_hash: "spec-#{pos}-#{ref}-#{alt}") do |a|
      a.assign_attributes(assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION, chromosome_accession: "NC_000020.11",
                          chrom_label: "chr20", pos: pos, end_pos: pos + ref.length - 1, ref: ref, alt: alt,
                          variant_class: ref.length == alt.length ? Allele::SNV : Allele::DEL)
    end
  end

  # reads: {role => [ref, alt]}
  def plant(on_run, pos, inheritance:, reads:, qd: nil, giab: nil, ref: "C", alt: "T")
    a = allele(pos, ref: ref, alt: alt)
    RunVariant.create!(analysis_run: on_run, allele: a, inheritance: inheritance, filter_status: "PASS", qd: qd,
                       first_pass_ordinal: 1, first_pass_template: FilterTemplates::DEFAULT)
    AlleleAnnotation.create!(allele: a, analysis_run: on_run, source_key: AlleleAnnotation::NATIVE_SOURCE,
                             payload: giab.nil? ? {} : { "in_giab_difficult" => giab })
    on_run.samples.each do |sample|
      ref_reads, alt_reads = reads.fetch(sample.pedigree_role)
      zygosity = alt_reads.to_i.zero? ? VariantCall::HOM_REF : VariantCall::HET
      VariantCall.create!(analysis_run: on_run, sample: sample, allele: a, zygosity: zygosity, genotype_quality: 60,
                          allele_depth_ref: ref_reads, allele_depth_alt: alt_reads,
                          depth: [ ref_reads, alt_reads ].compact.sum)
    end
    a
  end

  def payload(a) = AlleleAnnotation.find_by!(analysis_run: run, allele: a).payload

  let(:clean) { { "proband" => [ 20, 19 ], "mother" => [ 41, 0 ], "father" => [ 54, 0 ] } }
  let(:thin) { { "proband" => [ 30, 4 ], "mother" => [ 41, 0 ], "father" => [ 54, 0 ] } }

  it "writes a verdict with its reasons for each candidate and counts them in the receipt" do
    solid = plant(run, 100, inheritance: RunVariant::DE_NOVO, reads: clean, qd: 14.0, giab: false)
    artifact = plant(run, 200, inheritance: RunVariant::DE_NOVO_LOW_SUPPORT, reads: thin, qd: 0.5)
    checked = plant(run, 300, inheritance: RunVariant::MATERNAL, reads: clean, qd: 14.0, giab: true)

    receipt = described_class.new(run, recurrence: nil).annotate!

    expect(payload(solid)).to include("call_verdict" => "solid")
    expect(payload(artifact)["call_verdict"]).to eq("likely_artifact")
    expect(payload(artifact)["call_confidence"]["flags"].map { |f| f["code"] }).to eq(%w[proband_low_balance qd])
    expect(payload(checked)["call_verdict"]).to eq("check_reads")
    expect(payload(checked)["in_giab_difficult"]).to be(true)   # the annotation's own field is untouched
    expect(receipt).to include("verdicts" => { "solid" => 1, "check_reads" => 1, "likely_artifact" => 1 },
                               "recurrence" => "not counted")
    expect(run.reload.available_fields).to include("call_verdict")
  end

  it "counts recurrence only when asked, in the owner's runs, and not in a resubmission of the same family" do
    a = plant(run, 100, inheritance: RunVariant::DE_NOVO, reads: clean)
    other = trio_run(Job.create!(job_type: :vcf_file, status: :completed, user_id: owner), %w[KID2 MOM2 DAD2])
    plant(other, 100, inheritance: RunVariant::DE_NOVO, reads: clean)
    resubmitted = trio_run(Job.create!(job_type: :vcf_file, status: :completed, user_id: owner), %w[KID MOM DAD])
    plant(resubmitted, 100, inheritance: RunVariant::DE_NOVO, reads: clean)
    stranger = trio_run(Job.create!(job_type: :vcf_file, status: :completed, user_id: "user-2"), %w[KID3 MOM3 DAD3])
    plant(stranger, 100, inheritance: RunVariant::DE_NOVO, reads: clean)

    described_class.new(run, recurrence: nil).annotate!
    expect(payload(a)["call_verdict"]).to eq("solid")

    receipt = described_class.new(run, recurrence: "owner").annotate!
    expect(payload(a)["call_verdict"]).to eq("likely_artifact")
    expect(payload(a)["call_confidence"]["recurrence"]).to eq(1)
    expect(receipt["recurrence"]).to eq("scope" => "owner", "runs" => 1)
  end

  it "refuses a scope it does not have, and a run without a proband" do
    expect { described_class.new(run, recurrence: "everyone").annotate! }
      .to raise_error(RunAnnotator::PreflightError, /not a scope/)

    run.samples.where(pedigree_role: Sample::PROBAND).update_all(pedigree_role: Sample::SIBLING)
    expect { described_class.new(run, recurrence: nil).annotate! }.to raise_error(RunAnnotator::PreflightError, /no proband/)
  end

  it "runs after the de novo gate" do
    stages = LocalRunAnnotation::STAGES.keys
    expect(stages.index("call_confidence")).to be > stages.index("denovo_gate")
  end
end
