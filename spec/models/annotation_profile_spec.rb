require "rails_helper"

RSpec.describe AnnotationProfile do
  # The real TCAG header the profile targets.
  let(:header) do
    Rails.root.join("spec/fixtures/variants/tcag_header.txt").readlines.map(&:strip).reject(&:empty?)
  end
  let(:pattern) { AnnotationProfiles::TcagAnnovar::SAMPLE_PATTERN }

  describe ".signature_for" do
    it "is order-independent" do
      a = described_class.signature_for(%w[chrom pos ref alt], sample_pattern: pattern)
      b = described_class.signature_for(%w[alt ref pos chrom], sample_pattern: pattern)
      expect(a).to eq(b)
    end

    it "is independent of the family-specific sample names" do
      # Two trios with different sample ids must hash identically — otherwise the
      # profile would never match a second family's file.
      trio_a = AnnotationProfiles::TcagAnnovar.canonical_columns
      trio_b = trio_a.map { |c| c.gsub(/NEWGS01_[CMF]_\d+_\d+/) { |m| m.tr("0-9", "9") } }
      sig_a = described_class.signature_for(trio_a, sample_pattern: pattern)
      sig_b = described_class.signature_for(trio_b, sample_pattern: pattern)
      expect(sig_a).to eq(sig_b)
    end

    it "keeps single-column namespaces (DNG_exact:PP_DNM) distinct from sample columns" do
      # DNG_* columns contain ':' but are not per-sample; they must survive as stable
      # columns, so a header with and without them hashes differently.
      with_dng    = %w[FILTER DNG_exact:PP_DNM]
      without_dng = %w[FILTER]
      expect(described_class.signature_for(with_dng, sample_pattern: pattern))
        .not_to eq(described_class.signature_for(without_dng, sample_pattern: pattern))
    end
  end

  describe ".resolve" do
    before { AnnotationProfiles::TcagAnnovar.upsert! }

    it "resolves the seeded TCAG profile from the real header" do
      profile = described_class.resolve(header)
      expect(profile).to be_present
      expect(profile.key).to eq("tcag_annovar")
    end

    it "still resolves when columns are reordered and samples renamed" do
      shuffled = header.shuffle.map { |c| c.gsub(/NEWGS01_[CMF]_\d+_\d+/, "OTHERFAM_X") }
      expect(described_class.resolve(shuffled)&.key).to eq("tcag_annovar")
    end

    it "returns nil for an unrelated header" do
      expect(described_class.resolve(%w[foo bar baz])).to be_nil
    end
  end

  describe "the seeded TCAG profile" do
    before { AnnotationProfiles::TcagAnnovar.upsert! }

    it "maps every column in the real header (nothing silently unmapped)" do
      profile = described_class.resolve(header)
      re = Regexp.new(profile.sample_pattern)
      cols = profile.mapping["columns"]
      unmapped = header.reject { |c| cols.key?(c) || re.match?(c) }
      expect(unmapped).to be_empty
    end
  end
end
