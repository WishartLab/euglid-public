require "rails_helper"

# The record that holds a human's classification. Two properties matter more than
# the rest: a criterion string that means nothing must not be storable, and the
# row has to be able to say when its own classification disagrees with its own
# evidence.
RSpec.describe VariantAssessment do
  let(:allele) do
    hash = Allele.canonical_hash(assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
      chromosome_accession: "NC_000002.12", pos: 165_000_000, ref: "C", alt: "T")
    Allele.create!(assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
      chromosome_accession: "NC_000002.12", chrom_label: "chr2", pos: 165_000_000,
      end_pos: 165_000_000, ref: "C", alt: "T", allele_hash: hash, variant_class: Allele::SNV)
  end

  def build(**overrides)
    described_class.new({
      allele: allele, classification: VariantAssessment::VUS, criteria: [],
      author_user_id: SecureRandom.uuid, asserted_at: Time.current
    }.merge(overrides))
  end

  describe "criteria" do
    it "accepts ACMG codes, with or without a strength modifier" do
      expect(build(criteria: %w[PVS1 PM2_Supporting BP7])).to be_valid
    end

    # A string that AcmgCombiner cannot parse contributes nothing to the combined
    # class. Storing it would let a reviewer believe they had recorded evidence
    # that in fact went into an array nothing reads.
    it "refuses a string that is not one" do
      record = build(criteria: %w[PM2 PXX9])

      expect(record).not_to be_valid
      expect(record.errors[:criteria].join).to include("PXX9")
    end
  end

  describe "#overrides_combination?" do
    it "is false when the classification is what the criteria combine to" do
      expect(build(criteria: %w[PVS1 PM2_Supporting],
                   classification: VariantAssessment::LIKELY_PATHOGENIC))
        .not_to be_overrides_combination
    end

    it "is true when the reviewer departed from the points scale" do
      expect(build(criteria: %w[PVS1 PM2_Supporting],
                   classification: VariantAssessment::PATHOGENIC))
        .to be_overrides_combination
    end

    # The middle term is spelled differently on each side — "vus" here,
    # :uncertain_significance in the combiner — so this is the one that would
    # break if the translation were left to matching names.
    it "maps the combiner's uncertain_significance onto vus" do
      expect(build(criteria: [], classification: VariantAssessment::VUS))
        .not_to be_overrides_combination
    end
  end

  describe ".current_for" do
    let(:run) do
      job = Job.create!(job_type: :vcf_file, status: :completed)
      AnalysisRun.create!(job: job, assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
        annotation_provider: AnalysisRun::PROVIDER_NATIVE, study_design: AnalysisRun::SINGLETON,
        joint_called: false, records_in: 1, records_loaded: 1, records_rejected: 0)
    end

    it "returns only the head of the chain" do
      first = build(analysis_run: run, classification: VariantAssessment::VUS)
      first.save!
      second = build(analysis_run: run, classification: VariantAssessment::LIKELY_PATHOGENIC,
                     supersedes: first)
      second.save!

      expect(described_class.current_for(allele.id, run.id)).to eq([ second ])
    end

    # Postgres, not Rails, is what makes the chain linear — two reviewers can
    # both hold the same predecessor and submit at the same moment, and a
    # Rails-side check loses that race every time.
    it "refuses a second row superseding the same predecessor" do
      first = build(analysis_run: run)
      first.save!
      build(analysis_run: run, supersedes: first).save!

      expect { build(analysis_run: run, supersedes: first).save! }
        .to raise_error(ActiveRecord::RecordNotUnique)
    end
  end
end
