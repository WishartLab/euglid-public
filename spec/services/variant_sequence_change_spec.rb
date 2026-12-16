require "rails_helper"

# The pure parts of the sequence view: cutting a VCF allele down to what
# changed, and laying VEP's description of a protein change on the reference.
RSpec.describe VariantSequenceChange do
  describe ".trim" do
    it "drops VCF's anchor base from a deletion" do
      expect(described_class.trim("AAG", "A")).to eq(offset: 1, ref: "AG", alt: "")
    end

    it "keeps a substitution whole" do
      expect(described_class.trim("C", "T")).to eq(offset: 0, ref: "C", alt: "T")
    end

    it "leaves an insertion with nothing on the reference side" do
      expect(described_class.trim("A", "AGG")).to eq(offset: 1, ref: "", alt: "GG")
    end

    it "drops shared trailing bases too" do
      expect(described_class.trim("ACGT", "AGT")).to eq(offset: 1, ref: "C", alt: "")
    end
  end

  it "reverse-complements" do
    expect(described_class.reverse_complement("aacg")).to eq("CGTT")
  end

  describe ".altered_protein" do
    let(:reference) { "MRQLEK*" }

    it "substitutes a missense residue" do
      expect(described_class.altered_protein(reference: reference, start: 2, ref_aa: "R", alt_aa: "Q")).to eq("MQQLEK*")
    end

    it "ends the protein at a gained stop" do
      expect(described_class.altered_protein(reference: reference, start: 3, ref_aa: "Q", alt_aa: "*")).to eq("MR*")
    end

    it "removes an in-frame deletion's residues" do
      expect(described_class.altered_protein(reference: reference, start: 3, ref_aa: "QL", alt_aa: "-")).to eq("MREK*")
    end

    it "puts an insertion after the first of VEP's two positions" do
      expect(described_class.altered_protein(reference: reference, start: 2, ref_aa: "-", alt_aa: "K")).to eq("MRKQLEK*")
    end

    it "refuses residues the reference does not have there" do
      expect(described_class.altered_protein(reference: reference, start: 2, ref_aa: "W", alt_aa: "Q")).to be_nil
    end

    context "with a frameshift" do
      # FRYL c.3564_3565del in miniature: the deletion starts on the last base
      # of codon 4, so Downstream's frame starts at residue 5, where the new
      # frame reads a stop at once (p.Phe5Ter) and the protein loses 6 residues.
      let(:ten) { "MAACFKKKKK*" }

      it "cuts at an immediate stop" do
        expect(described_class.altered_protein(reference: ten, start: 4, ref_aa: "CF", alt_aa: "CX", frameshift: true,
                                               hgvsp: "p.Phe5Ter", cds_start: 12, downstream: "", length_change: -6))
          .to eq("MAAC*")
      end

      # AGRN c.101del in miniature: the change is in codon 3 (cds 8), HGVSp names
      # residue 3 as the first changed, and Downstream's frame starts there too.
      it "joins the unchanged start, HGVSp's first residue and Downstream's new frame" do
        expect(described_class.altered_protein(reference: ten, start: 3, ref_aa: "A", alt_aa: "X", frameshift: true,
                                               hgvsp: "p.Ala3GlyfsTer4", cds_start: 8, downstream: "GWQ",
                                               length_change: -5))
          .to eq("MAGWQ*")
      end

      it "refuses when the rebuilt length disagrees with Downstream's" do
        expect(described_class.altered_protein(reference: ten, start: 3, ref_aa: "A", alt_aa: "X", frameshift: true,
                                               hgvsp: "p.Ala3GlyfsTer4", cds_start: 8, downstream: "GWQ",
                                               length_change: -4)).to be_nil
      end

      it "refuses when Downstream's frame does not start with HGVSp's residue" do
        expect(described_class.altered_protein(reference: ten, start: 3, ref_aa: "A", alt_aa: "X", frameshift: true,
                                               hgvsp: "p.Ala3GlyfsTer4", cds_start: 8, downstream: "PWQ",
                                               length_change: -5)).to be_nil
      end

      it "refuses without the plugin's answer" do
        expect(described_class.altered_protein(reference: ten, start: 3, ref_aa: "A", alt_aa: "X", frameshift: true,
                                               hgvsp: "p.Ala3GlyfsTer4", cds_start: 8)).to be_nil
      end
    end
  end

  describe ".changed_spans" do
    it "marks one residue for a missense" do
      expect(described_class.changed_spans("MRQ*", "MWQ*")).to eq([ [ 2, 2 ], [ 2, 2 ] ])
    end

    it "marks the lost residues and the new stop for a gained stop" do
      expect(described_class.changed_spans("MRQLE*", "MR*", truncating: true)).to eq([ [ 3, 5 ], [ 3, 3 ] ])
      # Even where the residue before the new stop happens to match the old last one.
      expect(described_class.changed_spans("MRAE*", "ME*", truncating: true)).to eq([ [ 2, 4 ], [ 2, 3 ] ])
    end

    it "marks a point, not a residue, where residues were removed or added" do
      expect(described_class.changed_spans("MRQLEK*", "MREK*")).to eq([ [ 3, 4 ], [ 3, 2 ] ])
      expect(described_class.changed_spans("MRQ*", "MRKQ*")).to eq([ [ 3, 2 ], [ 3, 3 ] ])
    end

    it "marks a frameshift from its first changed residue to each protein's end" do
      expect(described_class.changed_spans("MAACFKKKKK*", "MAGWQ*", frameshift_first: 3)).to eq([ [ 3, 10 ], [ 3, 6 ] ])
    end

    it "marks nothing for a synonymous change" do
      expect(described_class.changed_spans("MRQ*", "MRQ*")).to eq([ nil, nil ])
    end
  end
end
