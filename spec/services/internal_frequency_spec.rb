require "rails_helper"

# How often this pipeline's own accumulated runs carry an allele (E8).
#
# Two properties matter more than the arithmetic. The run being annotated must not
# count itself, or a variant private to this proband reports 1/N instead of 0/N-1 —
# it would look like the rarest thing in the cohort rather than like something the
# cohort has never seen. And a cohort too small to anonymise anybody must refuse to
# answer, because "one other sample carries this" identifies a person in a database
# of three.
RSpec.describe "Internal cohort frequency" do
  def make_run(samples:)
    job = Job.create!(job_type: :vcf_file, status: :completed)
    # `records_loaded` is what makes a run count toward the denominator: a run that
    # loaded nothing is not a genome this pipeline has data for.
    run = AnalysisRun.create!(job: job, assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
                              annotation_provider: AnalysisRun::PROVIDER_NATIVE,
                              study_design: AnalysisRun::SINGLETON,
                              records_in: 1, records_loaded: 1, records_rejected: 0)
    samples.times { |i| run.samples.create!(name: "#{run.id}_S#{i}", ordinal: i) }
    run
  end

  def allele_at(pos)
    hash = Allele.canonical_hash(assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
                                 chromosome_accession: "NC_000001.11", pos: pos, ref: "A", alt: "G")
    Allele.find_by(allele_hash: hash) ||
      Allele.create!(assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
                     chromosome_accession: "NC_000001.11", chrom_label: "chr1", pos: pos,
                     end_pos: pos, ref: "A", alt: "G", allele_hash: hash,
                     variant_class: Allele::SNV)
  end

  # Give every sample of `run` a call on `allele`, so the sample count is what
  # varies rather than the number of rows.
  def carried_by(run, allele, zygosity: VariantCall::HET)
    run.samples.each do |sample|
      VariantCall.create!(analysis_run: run, sample: sample, allele: allele,
                          zygosity: zygosity, genotype: zygosity == VariantCall::HET ? "0/1" : "1/1")
    end
  end

  # The same people submitted again, which is what a re-ingest is: new runs, new
  # sample rows, identical names.
  def re_ingest(names)
    job = Job.create!(job_type: :vcf_file, status: :completed)
    run = AnalysisRun.create!(job: job, assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
                              annotation_provider: AnalysisRun::PROVIDER_NATIVE,
                              study_design: AnalysisRun::TRIO,
                              records_in: 1, records_loaded: 1, records_rejected: 0)
    names.each_with_index { |name, i| run.samples.create!(name: name, ordinal: i) }
    run
  end

  let(:subject_run) { make_run(samples: 3) }

  describe "re-ingesting the same people" do
    # Rows are not people. Every ingest writes new `samples` rows, so the same trio
    # submitted seven times used to make a cohort of twenty-one — not a drifting
    # frequency but the disclosure floor being defeated, the stage reporting counts
    # about three people while believing it had twenty.
    let(:trio) { %w[NA12878 NA12891 NA12892] }

    it "counts one trio once, however many times it is submitted" do
      7.times { re_ingest(trio) }

      expect(described_class_size).to eq(3)
    end

    it "leaves the floor intact against repeated submission" do
      7.times { re_ingest(trio) }

      expect(InternalCohortFrequency.new(subject_run)).not_to be_usable
    end

    it "counts genuinely different people separately" do
      re_ingest(trio)
      re_ingest(%w[HG002 HG003 HG004])

      expect(described_class_size).to eq(6)
    end

    it "counts a carrier once even when their run is submitted twice" do
      allele = allele_at(9_100)
      2.times do
        run = re_ingest(trio)
        VariantCall.create!(analysis_run: run, sample: run.samples.first,
                            allele: allele, zygosity: VariantCall::HET, genotype: "0/1")
      end

      counts = InternalCohortFrequency.new(subject_run).counts_for([ allele.id ])
      expect(counts[allele.id]).to eq(1)
    end
  end

  def described_class_size = InternalCohortFrequency.new(subject_run).cohort_size

  describe "the cohort" do
    it "counts samples in other runs, never its own" do
      allele = allele_at(100)
      carried_by(subject_run, allele)
      other = make_run(samples: 4)
      carried_by(other, allele)

      cohort = InternalCohortFrequency.new(subject_run)

      expect(cohort.cohort_size).to eq(4)   # the other run's samples, not this one's
      expect(cohort.counts_for([ allele.id ])).to eq(allele.id => 4)
    end

    # The property the exclusion exists for. Without it this reads 3/7 rather than
    # 0/4 — a private variant looking like a cohort polymorphism.
    it "reports zero for a variant only this run carries" do
      allele = allele_at(200)
      carried_by(subject_run, allele)
      make_run(samples: 25)   # a cohort that has never seen it

      cohort = InternalCohortFrequency.new(subject_run)

      expect(cohort.counts_for([ allele.id ])).to eq({})
    end

    # A hom_ref call is a sample that was looked at and did not have it; missing is
    # a sample nobody could call. Neither is a carrier.
    it "counts only samples that actually carry the allele" do
      allele = allele_at(300)
      ref_run = make_run(samples: 5)
      carried_by(ref_run, allele, zygosity: VariantCall::HOM_REF)
      alt_run = make_run(samples: 2)
      carried_by(alt_run, allele, zygosity: VariantCall::HOM_ALT)

      cohort = InternalCohortFrequency.new(subject_run)

      expect(cohort.cohort_size).to eq(7)   # both other runs' samples
      expect(cohort.counts_for([ allele.id ])).to eq(allele.id => 2)
    end
  end

  describe "the disclosure floor" do
    # A run that loaded nothing is not a genome, and must not pad the denominator
    # that decides whether counts are safe to publish.
    it "does not count a run that loaded no data" do
      empty = make_run(samples: 30)
      empty.update!(records_loaded: 0)

      expect(InternalCohortFrequency.new(subject_run).cohort_size).to eq(0)
    end

    it "refuses a cohort small enough that a count identifies somebody" do
      make_run(samples: 3)

      cohort = InternalCohortFrequency.new(subject_run)

      expect(cohort).not_to be_usable
      expect(cohort.refusal).to include("below the #{InternalCohortFrequency::MIN_COHORT}")
    end

    it "answers once the cohort is large enough" do
      make_run(samples: InternalCohortFrequency::MIN_COHORT)

      expect(InternalCohortFrequency.new(subject_run)).to be_usable
    end
  end

  describe "the stage" do
    let!(:allele) { allele_at(400) }

    before do
      RunVariant.create!(analysis_run: subject_run, allele: allele, first_pass_ordinal: 1)
      subject_run.analysis_passes.create!(
        filter_set: FilterSet.create!(name: "t", version: 1, definition: { "all" => [] }),
        ordinal: 1, variant_count: 1, new_variant_count: 1
      )
      AlleleAnnotationWriter.new(subject_run).merge!(allele.id => { "gene_symbol" => "SCN2A" })
    end

    def payload
      AlleleAnnotation.find_by!(allele_id: allele.id, analysis_run_id: subject_run.id,
                                source_key: AlleleAnnotation::NATIVE_SOURCE).payload
    end

    it "writes the count, the denominator and the rate" do
      cohort = make_run(samples: 25)
      carried_by(cohort, allele)

      InternalFrequencyRunAnnotator.new(subject_run).annotate!

      expect(payload).to include("internal_carrier_count" => 25, "internal_cohort_size" => 25,
                                 "internal_frequency" => 1.0)
    end

    # Zero is a real answer: the cohort was consulted and nobody else carries it.
    # That is different from the field being absent, which is what a refused stage
    # leaves behind.
    it "writes a zero rather than nothing for an allele nobody else carries" do
      make_run(samples: 25)

      InternalFrequencyRunAnnotator.new(subject_run).annotate!

      expect(payload["internal_carrier_count"]).to eq(0)
      expect(payload["internal_frequency"]).to eq(0.0)
    end

    # The cold start, which is the normal state of a new host. A cascade naming the
    # field then reports NOT EVALUATED rather than treating every variant as absent
    # from a cohort that does not exist.
    it "refuses on a cold start rather than reporting everything as absent" do
      expect { InternalFrequencyRunAnnotator.new(subject_run).annotate! }
        .to raise_error(RunAnnotator::PreflightError, /below the/)

      expect(subject_run.reload.available_fields).not_to include("internal_frequency")
    end

    it "publishes the fields once it has run" do
      make_run(samples: 25)

      InternalFrequencyRunAnnotator.new(subject_run).annotate!

      expect(subject_run.reload.available_fields)
        .to include("internal_frequency", "internal_carrier_count", "internal_cohort_size")
    end

    # Counts only, never itemised. There is no code path that returns which runs
    # carry an allele, and the receipt says so where an operator will read it.
    it "states on the receipt that it never itemises" do
      make_run(samples: 25)

      receipt = InternalFrequencyRunAnnotator.new(subject_run).annotate!

      expect(receipt["cohort_samples"]).to eq(25)
      expect(receipt["disclosure"]).to include("never listed")
    end
  end
end
