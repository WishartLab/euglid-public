require "rails_helper"

RSpec.describe VariantCall do
  describe ".zygosity_from_gt" do
    it "reads the common diploid genotypes" do
      expect(described_class.zygosity_from_gt("0/1")).to eq("het")
      expect(described_class.zygosity_from_gt("1/1")).to eq("hom_alt")
      expect(described_class.zygosity_from_gt("0/0")).to eq("hom_ref")
    end

    it "treats a phased GT the same as unphased" do
      expect(described_class.zygosity_from_gt("1|1")).to eq("hom_alt")
      expect(described_class.zygosity_from_gt("0|1")).to eq("het")
    end

    it "labels a full no-call as missing, NOT hom_ref" do
      # The distinction the de novo no-call guard depends on.
      expect(described_class.zygosity_from_gt("./.")).to eq("missing")
      expect(described_class.zygosity_from_gt(".|.")).to eq("missing")
    end

    it "handles haploid calls (sex chromosomes, mito)" do
      expect(described_class.zygosity_from_gt("1")).to eq("hemi")
      expect(described_class.zygosity_from_gt("0")).to eq("hom_ref")
    end

    it "reads a compound-het-shaped 1/2 as het" do
      expect(described_class.zygosity_from_gt("1/2")).to eq("het")
    end
  end

  describe "#confident_hom_ref?" do
    it "is true only for a called hom_ref meeting depth and GQ floors" do
      call = described_class.new(zygosity: "hom_ref", depth: 30, genotype_quality: 99)
      expect(call.confident_hom_ref?(min_depth: 10, min_gq: 20)).to be(true)
    end

    it "is false for a shallow or low-quality hom_ref" do
      shallow = described_class.new(zygosity: "hom_ref", depth: 4, genotype_quality: 99)
      lowgq   = described_class.new(zygosity: "hom_ref", depth: 30, genotype_quality: 5)
      expect(shallow.confident_hom_ref?(min_depth: 10, min_gq: 20)).to be(false)
      expect(lowgq.confident_hom_ref?(min_depth: 10, min_gq: 20)).to be(false)
    end

    it "is true for a hom_ref a copy-number caller's reference segment backs, with no depth or GQ" do
      segment = described_class.new(zygosity: "hom_ref", format_fields: { "EUGLID_REF" => 1 })
      expect(segment.confident_hom_ref?(min_depth: 10, min_gq: 20)).to be(true)
      expect(described_class.new(zygosity: "missing", format_fields: { "EUGLID_REF" => 1 })
               .confident_hom_ref?(min_depth: 10, min_gq: 20)).to be(false)
    end

    it "is false for a missing call regardless of depth (no-call is never hom_ref)" do
      call = described_class.new(zygosity: "missing", depth: 30, genotype_quality: 99)
      expect(call.confident_hom_ref?(min_depth: 10, min_gq: 20)).to be(false)
    end
  end
end
