require "rails_helper"

# The first fixture in this repo that is not GIAB-shaped, and the bug it exists
# for had already shipped.
#
# Every VCF fixture here is cut from a GIAB benchmark release, and GIAB carries
# none of the caller QC annotations the published cascade filters on — no VQSLOD,
# no FS, no QD, no MQRankSum. So `VcfTableIngester#site_qc_from` built its row
# hash from whatever INFO keys each record happened to carry, and on every fixture
# that hash was the same two keys on every record. It could not vary, so nothing
# caught that it was built from the record rather than from the mapping.
#
# The first real GATK callset ingested aborted outright: `insert_all` raises
# "All objects being inserted must have the same keys", and GATK omits MQRankSum
# and ReadPosRankSum wherever reads do not support both alleles — 479 of 127,912
# records on that file (F18). A whole run lost to a field 0.4% of sites lack.
#
# This slice is 234 records of the 1000 Genomes high-coverage GATK callset
# (20201028_3202_raw_GT_with_annot, chr21:44,500,000-44,509,000, CEU trio
# NA12878/NA12891/NA12892), trimmed to the QC INFO block and one contig. It was
# selected, not sampled: every filtered site in the window, one PASS site in five,
# and — the point — the one record that carries no MQRankSum and no
# ReadPosRankSum. Nine distinct INFO key sets across 234 records, against exactly
# one across all twenty of hg002_slice.
RSpec.describe "Ingesting a real GATK callset" do
  let(:fixture) { Rails.root.join("spec/fixtures/variants/gatk_trio_chr21.vcf").to_s }
  let(:run) do
    job = Job.create!(job_type: :vcf_file, status: :running, genome_file_path: fixture)
    VcfTableIngester.new(job).ingest!
  end

  # 234 VCF lines carrying 383 ALT alleles — 126 of the lines are multi-allelic,
  # which no GIAB fixture here is either. The ingester splits one row per ALT, so
  # `records_loaded` counting higher than `records_in` is the split working, not
  # a miscount.
  it "loads every alternate allele of every record" do
    expect(run.records_in).to eq(234)
    expect(run.records_loaded).to eq(383)
    expect(run.records_rejected).to eq(0)
    expect(run.run_variants.count).to eq(383)
  end

  # The regression itself. The batch contains one record with two fewer INFO keys
  # than its 233 neighbours, and before F18 that alone ended the run.
  it "survives a batch whose records carry different INFO keys" do
    shapes = run.run_variants.pluck(:extra).map { |extra| extra.keys.sort }.uniq
    expect(shapes.size).to be > 1
  end

  # Not merely "it did not crash". Every mapped column has to be present on every
  # row — nil where the record omitted it — because a column that is absent on
  # some rows and null on others cannot be filtered on consistently, and the
  # cascade would quietly match a different set depending on the batch.
  it "gives every row the same mapped columns, null where the record was silent" do
    without = run.run_variants.where(mq_rank_sum: nil)

    expect(without.count).to eq(1)
    expect(without.first.read_pos_rank_sum).to be_nil
    # And the rest of that same row's QC survived — this is a missing field, not
    # a dropped record.
    expect(without.first.vqslod).to be_present
    expect(without.first.qd).to be_present
  end

  it "carries the QC block the published cascade filters on" do
    expect(run.available_fields)
      .to include("vqslod", "site_depth", "fs", "qd", "mq", "mq_rank_sum", "read_pos_rank_sum")
  end

  # VQSLOD is why this file was fetched at all. `newgs_snv` pass 3 filters on
  # `vqslod >= 0`, and no GIAB release can supply it: GIAB is not VQSR-recalibrated,
  # so before this fixture the published cascade's third pass had no input in the
  # test suite and could only be checked by hand against a downloaded file.
  it "spans both sides of the VQSLOD threshold the published cascade uses" do
    scores = run.run_variants.where.not(vqslod: nil).pluck(:vqslod)

    expect(scores.count).to eq(383)
    expect(scores.min).to be < 0
    expect(scores.max).to be > 0
  end

  # GIAB fixtures carry "." or PASS and nothing else, so no fixture had ever shown
  # the ingester a VQSR tranche label.
  it "records the tranche labels VQSR writes into FILTER" do
    statuses = run.run_variants.group(:filter_status).count

    expect(statuses["PASS"]).to eq(213)
    expect(statuses.keys).to include("VQSRTrancheSNP99.80to100.00",
                                     "VQSRTrancheINDEL99.00to100.00")
  end

  # Three samples, and no pedigree at all. The names are the real coriell IDs and
  # carry none of the _C_/_M_/_F_ hints StudyDesignResolver reads, so the run is a
  # cohort — correctly. NA12878/NA12891/NA12892 *are* a trio, and the resolver
  # does not know that, because nothing in the file says so. Declaring TRIO here
  # by renaming the samples would have made the fixture agree with a fact the
  # ingester cannot see; `ROLES=` on the rake task is how a real submitter says it.
  it "reads three samples, and no pedigree the file does not state" do
    expect(run.samples.pluck(:name)).to eq(%w[NA12878 NA12891 NA12892])
    expect(run.study_design).to eq(AnalysisRun::COHORT)
    expect(run.samples.pluck(:pedigree_role).compact).to be_empty
  end
end
