require "rails_helper"

# Converting a run that copied its cached annotations must not change a single
# payload a reader sees; everything else here follows from that.
RSpec.describe RunAnnotationCompactor do
  let(:snapshot) { "v1:a67f145f0353cfc3aabb1d7b23fbd1a7" }
  let(:run) do
    job = Job.create!(job_type: :vcf_file, status: :running)
    AnalysisRun.create!(job: job, assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
                        annotation_provider: AnalysisRun::PROVIDER_NATIVE, study_design: AnalysisRun::SINGLETON,
                        tool_versions: { "_annotate" => { "cache" => { "snapshot" => snapshot } } })
  end
  let(:source) { RunPayloads::SOURCE }

  def allele!(pos, surfaced: false)
    allele = Allele.create!(
      assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION, chromosome_accession: "NC_000001.11",
      chrom_label: "chr1", pos: pos, end_pos: pos, ref: "A", alt: "G", variant_class: Allele::SNV,
      allele_hash: Allele.canonical_hash(assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
                                         chromosome_accession: "NC_000001.11", pos: pos, ref: "A", alt: "G"),
      created_at: Time.current
    )
    RunVariant.create!(analysis_run_id: run.id, allele_id: allele.id, first_pass_ordinal: (1 if surfaced))
    allele
  end

  def cached!(allele, payload) =
    AlleleAnnotation.create!(allele: allele, analysis_run_id: nil, source_key: source, catalog_snapshot: snapshot, payload: payload)

  def copied!(allele, payload) =
    AlleleAnnotation.create!(allele: allele, analysis_run: run, source_key: source, payload: payload)

  def merged = RunPayloads.fetch(run.reload, run.run_variants.pluck(:allele_id))

  let!(:common) { allele!(100).tap { |a| [ :cached!, :copied! ].each { |m| send(m, a, "gnomad_exome_all" => 0.3, "gene_symbol" => "TTN") } } }
  let!(:layered) do
    allele!(200).tap do |a|
      cached!(a, "gnomad_exome_all" => 0.002, "spliceai_ds_max" => 0.1)
      copied!(a, "gnomad_exome_all" => 0.002, "spliceai_ds_max" => 0.6, "clinvar_clnsig" => "Benign")
    end
  end
  let!(:candidate) do
    allele!(300, surfaced: true).tap do |a|
      cached!(a, "gnomad_exome_all" => 0.0001)
      copied!(a, "gnomad_exome_all" => 0.0001, "acmg_classification" => "uncertain_significance")
    end
  end
  let!(:uncached) { allele!(400).tap { |a| copied!(a, "gnomad_exome_all" => 0.01) } }

  it "counts what it would do, and writes nothing" do
    survey = described_class.new(run).survey

    expect(survey.to_h).to eq(rows: 4, no_base: 1, identical: 1, extra_keys: 2, base_has_more: 0, candidates: 1)
    expect(run.reload.tool_versions).not_to have_key("_annotation_base")
  end

  it "leaves every payload a reader sees exactly as it was" do
    before = merged

    described_class.new(run).compact!

    expect(merged).to eq(before)
  end

  it "deletes the copies, keeps only differing keys, and leaves candidates and uncached rows whole" do
    result = described_class.new(run).compact!

    own = AlleleAnnotation.where(analysis_run_id: run.id).pluck(:allele_id, :payload).to_h
    expect(result).to eq("deleted" => 1, "stripped" => 1)
    expect(own).to eq(
      layered.id => { "spliceai_ds_max" => 0.6, "clinvar_clnsig" => "Benign" },
      candidate.id => { "gnomad_exome_all" => 0.0001, "acmg_classification" => "uncertain_significance" },
      uncached.id => { "gnomad_exome_all" => 0.01 }
    )
    expect(RunPayloads.base_snapshot(run.reload)).to eq(snapshot)
  end

  it "refuses a run whose rows lack a key their cache row has, and changes nothing" do
    AlleleAnnotation.find_by!(allele_id: common.id, analysis_run_id: nil).update!(payload: { "gnomad_exome_all" => 0.3,
                                                                                            "gene_symbol" => "TTN",
                                                                                            "pext_mean" => 0.9 })

    expect { described_class.new(run).compact! }.to raise_error(described_class::Error, /1 of run .* lack keys/)
    expect(AlleleAnnotation.where(analysis_run_id: run.id).count).to eq(4)
    expect(run.reload.tool_versions).not_to have_key("_annotation_base")
  end

  it "refuses a run that already reads a different base" do
    run.update!(tool_versions: run.tool_versions.merge("_annotation_base" => { "snapshot" => "v1:other" }))

    expect { described_class.new(run).compact! }.to raise_error(described_class::Error, /already reads base v1:other/)
  end

  it "keeps the base it records out of the cache prune" do
    described_class.new(run).compact!
    AlleleAnnotation.where(analysis_run_id: nil).update_all(updated_at: 1.month.ago)

    expect(AnnotationCache.prune!(dry_run: true)["prunable"]).not_to have_key(snapshot)
  end
end
