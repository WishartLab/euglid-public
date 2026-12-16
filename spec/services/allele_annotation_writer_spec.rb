require "rails_helper"

RSpec.describe AlleleAnnotationWriter do
  it "merges stage payloads into one filter-facing row and is idempotent" do
    job = Job.create!(job_type: :vcf_file, status: :running)
    run = AnalysisRun.create!(
      job: job, assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
      annotation_provider: AnalysisRun::PROVIDER_NATIVE, study_design: AnalysisRun::SINGLETON
    )
    allele = Allele.create!(
      assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
      chromosome_accession: "NC_000001.11", chrom_label: "chr1", pos: 100,
      end_pos: 100, ref: "A", alt: "G", variant_class: Allele::SNV,
      allele_hash: Allele.canonical_hash(
        assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
        chromosome_accession: "NC_000001.11", pos: 100, ref: "A", alt: "G"
      ), created_at: Time.current
    )
    writer = described_class.new(run)
    writer.merge!(allele.id => { "gnomad_exome_all" => 0.001 })
    writer.merge!(allele.id => { "effect" => "missense_variant" })
    writer.merge!(allele.id => { "effect" => "missense_variant" })

    expect(run.allele_annotations.count).to eq(1)
    expect(run.allele_annotations.first.payload).to include(
      "gnomad_exome_all" => 0.001, "effect" => "missense_variant"
    )
  end

  # The slice reaches Postgres as one JSON document rather than through
  # upsert_all. What lands has to be what upsert_all would have stored, values
  # whose encoding could drift included.
  it "stores every kind of value a source returns exactly as given" do
    job = Job.create!(job_type: :vcf_file, status: :running)
    run = AnalysisRun.create!(
      job: job, assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
      annotation_provider: AnalysisRun::PROVIDER_NATIVE, study_design: AnalysisRun::SINGLETON
    )
    alleles = [ 100, 200 ].map do |pos|
      Allele.create!(
        assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
        chromosome_accession: "NC_000001.11", chrom_label: "chr1", pos: pos,
        end_pos: pos, ref: "A", alt: "G", variant_class: Allele::SNV,
        allele_hash: Allele.canonical_hash(
          assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
          chromosome_accession: "NC_000001.11", pos: pos, ref: "A", alt: "G"
        ), created_at: Time.current
      )
    end
    payload = {
      "hgvsp" => "p.Asn883His", "note" => "it's \"quoted\" — ü, 中, \\ and \u0001",
      "af" => 1.5e-07, "count" => 9_007_199_254_740_993, "absent" => nil, "flag" => false,
      "genes" => [ "SCN2A", nil, 3 ], "nested" => { "rank" => [ 1, 2 ], "why" => {} }
    }

    described_class.new(run).merge!(alleles[0].id => payload, alleles[1].id => { symbol_key: "x" })

    rows = run.allele_annotations.order(:allele_id).to_a
    expect(rows.map(&:payload)).to eq([ payload, { "symbol_key" => "x" } ])
    expect(rows.map(&:match_method)).to all(eq(AlleleAnnotation::MATCH_EXACT_NORMALIZED))
    expect(rows.map(&:catalog_snapshot)).to all(be_nil)
    expect(rows.map(&:source_key)).to all(eq(AlleleAnnotation::NATIVE_SOURCE))
    expect(rows.map(&:created_at)).to all(be_within(1.minute).of(Time.current))
  end

  it "writes a batch larger than one slice" do
    job = Job.create!(job_type: :vcf_file, status: :running)
    run = AnalysisRun.create!(
      job: job, assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
      annotation_provider: AnalysisRun::PROVIDER_NATIVE, study_design: AnalysisRun::SINGLETON
    )
    stub_const("AlleleAnnotationWriter::BATCH_SIZE", 2)
    ids = (1..5).map do |pos|
      Allele.create!(
        assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
        chromosome_accession: "NC_000001.11", chrom_label: "chr1", pos: pos,
        end_pos: pos, ref: "A", alt: "G", variant_class: Allele::SNV,
        allele_hash: Allele.canonical_hash(
          assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
          chromosome_accession: "NC_000001.11", pos: pos, ref: "A", alt: "G"
        ), created_at: Time.current
      ).id
    end

    written = described_class.bulk_upsert!(
      ids.index_with { |id| { "pos" => id } }, run_id: run.id, source_key: AlleleAnnotation::NATIVE_SOURCE,
      conflict: described_class::RUN_CONFLICT, on_duplicate: described_class::MERGE
    )

    expect(written).to eq(5)
    expect(run.allele_annotations.pluck(:allele_id, :payload).to_h)
      .to eq(ids.index_with { |id| { "pos" => id } })
  end
end

# The merge happens in Postgres via jsonb `||` rather than by reading the row into
# Ruby and merging there. Serial stages would tolerate read-modify-write; this is
# what makes it safe to run sources concurrently, and the failure mode of getting
# it wrong is a silently incomplete payload rather than a raised error.
#
# Runs outside the usual transaction, because a second connection cannot see rows
# written inside an uncommitted one — the test would pass for the wrong reason.
RSpec.describe AlleleAnnotationWriter, "under concurrent writers" do
  self.use_transactional_tests = false

  let!(:job) { Job.create!(job_type: :vcf_file, status: :running) }
  let!(:run) do
    AnalysisRun.create!(
      job: job, assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
      annotation_provider: AnalysisRun::PROVIDER_NATIVE, study_design: AnalysisRun::SINGLETON
    )
  end
  let!(:allele) do
    Allele.create!(
      assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
      chromosome_accession: "NC_000001.11", chrom_label: "chr1", pos: 4242,
      end_pos: 4242, ref: "A", alt: "G", variant_class: Allele::SNV,
      allele_hash: Allele.canonical_hash(
        assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
        chromosome_accession: "NC_000001.11", pos: 4242, ref: "A", alt: "G"
      ), created_at: Time.current
    )
  end

  after do
    AlleleAnnotation.where(analysis_run_id: run.id).delete_all
    RunVariant.where(analysis_run_id: run.id).delete_all
    AnalysisRun.where(id: run.id).delete_all
    Job.where(id: job.id).delete_all
    Allele.where(id: allele.id).delete_all
  end

  it "loses no field when two sources patch the same allele at once" do
    # Disjoint keys, as two annotation sources would produce. Read-modify-write
    # keeps whichever committed last and drops the other.
    fields = 40
    threads = 2.times.map do |t|
      Thread.new do
        ActiveRecord::Base.connection_pool.with_connection do
          writer = described_class.new(run)
          fields.times { |i| writer.merge!(allele.id => { "source#{t}_field#{i}" => i }) }
        end
      end
    end
    threads.each(&:join)

    payload = AlleleAnnotation.find_by!(
      allele_id: allele.id, analysis_run_id: run.id,
      source_key: AlleleAnnotation::NATIVE_SOURCE
    ).payload

    expect(AlleleAnnotation.where(allele_id: allele.id, analysis_run_id: run.id).count).to eq(1)
    expect(payload.keys.size).to eq(fields * 2)
    fields.times do |i|
      expect(payload).to include("source0_field#{i}" => i, "source1_field#{i}" => i)
    end
  end
end

# jsonb `||` cannot remove a key, and that is the whole reason `owns:` exists.
# On the first real CNV run the structural source tightened the rule producing
# cnv_population_frequency and stopped emitting it for two calls — and the
# previous run's 1.0 stayed on the row, still being read by the rarity filter.
RSpec.describe AlleleAnnotationWriter, "retracting the fields a stage owns" do
  let(:run) do
    job = Job.create!(job_type: :vcf_file, status: :running)
    AnalysisRun.create!(
      job: job, assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
      annotation_provider: AnalysisRun::PROVIDER_NATIVE, study_design: AnalysisRun::SINGLETON
    )
  end

  def allele_at(pos)
    Allele.create!(
      assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
      chromosome_accession: "NC_000001.11", chrom_label: "chr1", pos: pos,
      end_pos: pos, ref: "A", alt: "G", variant_class: Allele::SNV,
      allele_hash: Allele.canonical_hash(
        assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
        chromosome_accession: "NC_000001.11", pos: pos, ref: "A", alt: "G"
      ), created_at: Time.current
    )
  end

  def payload_at(allele) = run.allele_annotations.find_by(allele_id: allele.id).payload

  let(:owned) { %w[cnv_kind cnv_population_frequency cnv_dgv_frequency] }
  let(:writer) { described_class.new(run, owns: owned) }

  it "drops a field the source no longer asserts" do
    allele = allele_at(100)
    writer.merge!(allele.id => { "cnv_kind" => "loss", "cnv_population_frequency" => 1.0 })

    writer.merge!(allele.id => { "cnv_kind" => "loss" })

    expect(payload_at(allele)).to eq({ "cnv_kind" => "loss" })
  end

  it "leaves another source's fields alone" do
    allele = allele_at(100)
    described_class.new(run).merge!(allele.id => { "gnomad_exome_all" => 0.001,
                                                   "gene_symbol" => "SCN1A" })
    writer.merge!(allele.id => { "cnv_kind" => "loss", "cnv_population_frequency" => 1.0 })

    writer.merge!(allele.id => { "cnv_kind" => "gain" })

    expect(payload_at(allele)).to eq(
      { "gnomad_exome_all" => 0.001, "gene_symbol" => "SCN1A", "cnv_kind" => "gain" }
    )
  end

  it "touches no allele outside the patch" do
    kept = allele_at(100)
    writer.merge!(kept.id => { "cnv_kind" => "loss" })
    other = allele_at(200)

    writer.merge!(other.id => { "cnv_kind" => "gain" })

    expect(payload_at(kept)).to eq({ "cnv_kind" => "loss" })
  end

  it "merges without removing anything when the writer owns nothing" do
    allele = allele_at(100)
    plain = described_class.new(run)
    plain.merge!(allele.id => { "cnv_kind" => "loss", "cnv_population_frequency" => 1.0 })

    plain.merge!(allele.id => { "cnv_kind" => "gain" })

    expect(payload_at(allele)).to eq(
      { "cnv_kind" => "gain", "cnv_population_frequency" => 1.0 }
    )
  end

  it "creates the row normally on a first write" do
    allele = allele_at(100)

    writer.merge!(allele.id => { "cnv_kind" => "loss" })

    expect(payload_at(allele)).to eq({ "cnv_kind" => "loss" })
  end

  # The regression this design avoids. A keyword on merge! reinterpreted every
  # existing `merge!(id => {...})` call as keyword arguments under Ruby 3.4 and
  # raised — including inside the threaded spec in this file, whose rows then escaped
  # the test transaction and poisoned unrelated specs. Ownership belongs to the
  # stage, not to a batch, so it belongs on the constructor.
  it "still takes a bare hash of patches, as every caller passes" do
    allele = allele_at(100)

    expect { writer.merge!(allele.id => { "cnv_kind" => "loss" }) }.not_to raise_error
  end
end
