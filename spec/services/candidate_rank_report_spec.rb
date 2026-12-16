require "rails_helper"

# Where a solved case's causal variant sits in the candidate list: the top-k
# measure the phenotype tools are compared on.
RSpec.describe CandidateRankReport do
  let(:job) { Job.create!(job_type: :vcf_file, status: :completed) }

  def run_with(fields)
    AnalysisRun.create!(job: Job.create!(job_type: :vcf_file, status: :completed),
                        assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
                        annotation_provider: AnalysisRun::PROVIDER_NATIVE, study_design: AnalysisRun::TRIO,
                        available_fields: fields)
  end

  def plant(run, pos:, payload: {}, surfaced: true)
    hash = Allele.canonical_hash(assembly_accession: run.assembly_accession,
                                 chromosome_accession: "NC_000020.11", pos: pos, ref: "C", alt: "T")
    allele = Allele.find_or_create_by!(allele_hash: hash) do |record|
      record.assign_attributes(assembly_accession: run.assembly_accession, chromosome_accession: "NC_000020.11",
                               chrom_label: "chr20", pos: pos, end_pos: pos, ref: "C", alt: "T",
                               variant_class: Allele::SNV)
    end
    RunVariant.create!(analysis_run: run, allele: allele, first_pass_ordinal: surfaced ? 1 : nil,
                       first_pass_template: FilterTemplates::DEFAULT)
    AlleleAnnotation.create!(allele: allele, analysis_run: run, source_key: AlleleAnnotation::NATIVE_SOURCE,
                             payload: payload)
    allele
  end

  it "gives the causal variant's row under Exomiser's order and under the evidence order" do
    run = run_with(%w[acmg_classification exomiser_rank])
    plant(run, pos: 100, payload: { "acmg_classification" => "pathogenic", "exomiser_rank" => 7 })
    plant(run, pos: 200, payload: { "acmg_classification" => "uncertain_significance", "exomiser_rank" => 1 })
    plant(run, pos: 300, payload: { "acmg_classification" => "likely_pathogenic", "exomiser_rank" => nil })

    found = described_class.new(run).locate("chr20:200:C:T", label: "case A")

    expect(found).to have_attributes(label: "case A", candidates: 3, exomiser_rank: 1)
    expect(found.positions).to eq("exomiser" => 1, "evidence" => 3)
    expect(found).not_to be_missed
  end

  it "reads the spellings a variant is written in" do
    run = run_with([])
    allele = plant(run, pos: 63_413_555)

    [ "chr20:63413555:C:T", "20-63413555-C-T", "chr20:63,413,555:C>T", "NC_000020.11:63413555:c:t" ].each do |text|
      expect(described_class.allele_in(run, text)).to eq(allele)
    end
    expect { described_class.allele_in(run, "KCNQ2 p.Arg213Trp") }.to raise_error(described_class::Error, /not a variant/)
    expect { described_class.new(run).locate("chr20:1:C:T") }.to raise_error(described_class::Error, /no allele/)
  end

  it "reports a causal variant the cascade did not surface as missed, and leaves out an order the run lacks" do
    run = run_with(%w[acmg_classification])
    plant(run, pos: 100, payload: { "acmg_classification" => "pathogenic" })
    plant(run, pos: 200, surfaced: false)

    found = described_class.new(run).locate("chr20:200:C:T")

    expect(found.positions).to eq("evidence" => nil)
    expect(found).to be_missed
  end

  it "counts the cases whose causal variant is in the first one, five and ten rows" do
    ranked = run_with(%w[exomiser_rank])
    (1..12).each { |n| plant(ranked, pos: n * 100, payload: { "exomiser_rank" => n }) }
    plant(ranked, pos: 9_900, surfaced: false)
    report = described_class.new(ranked)
    cases = [ "chr20:100:C:T", "chr20:400:C:T", "chr20:1200:C:T", "chr20:9900:C:T" ].map { |v| report.locate(v) }

    expect(described_class.summary(cases)["exomiser"]).to eq(1 => 1, 5 => 2, 10 => 2, "missed" => 1, "cases" => 4)
  end
end
