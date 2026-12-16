require "rails_helper"

# F12. family_id, sex and affected have been columns since the schema was written
# and only `affected` was ever set — for the proband, only when a phenotype was
# submitted. A PED file is how the rest of the field states a pedigree, and it
# carries the one thing a ROLES= argument cannot: parentage as a relation, from
# which the roles follow instead of being asserted a second time.
RSpec.describe PedigreeFile do
  def ped(text) = described_class.new(text)

  TRIO = <<~PED.freeze
    #family individual father mother sex phenotype
    FAM1    HG002      HG003  HG004  1   2
    FAM1    HG003      0      0      1   1
    FAM1    HG004      0      0      2   1
  PED

  describe "reading a trio" do
    it "derives the roles from parentage" do
      roles = ped(TRIO).derive_roles

      expect(roles).to eq("HG002" => Sample::PROBAND,
                          "HG003" => Sample::FATHER,
                          "HG004" => Sample::MOTHER)
    end

    it "carries family, sex and affected onto every sample" do
      attrs = ped(TRIO).sample_attributes

      expect(attrs["HG002"]).to eq(pedigree_role: Sample::PROBAND, family_id: "FAM1",
                                   sex: "male", affected: true)
      expect(attrs["HG004"]).to eq(pedigree_role: Sample::MOTHER, family_id: "FAM1",
                                   sex: "female", affected: false)
    end

    it "ignores comments, blank lines and extra columns" do
      attrs = ped("\n# a comment\n#{TRIO}FAM1 HG005 HG003 HG004 2 1 extra\n").sample_attributes
      expect(attrs.keys).to contain_exactly("HG002", "HG003", "HG004", "HG005")
    end
  end

  describe "unknown stays unknown" do
    # The distinction the pipeline turns on. An untested parent of an affected
    # child is exactly the person whose status must not be assumed: `affected:
    # false` there would let a de novo call rest on a fact nobody established.
    it "reads phenotype 0 and -9 as unknown rather than unaffected" do
      attrs = ped(<<~PED).sample_attributes
        FAM1 KID  DAD  MUM  1 2
        FAM1 DAD  0    0    1 0
        FAM1 MUM  0    0    2 -9
      PED

      expect(attrs["KID"][:affected]).to be(true)
      expect(attrs["DAD"]).not_to have_key(:affected)
      expect(attrs["MUM"]).not_to have_key(:affected)
    end

    it "reads sex 0 as unknown rather than guessing" do
      attrs = ped(<<~PED).sample_attributes
        FAM1 KID DAD MUM 0 2
        FAM1 DAD 0   0   1 1
        FAM1 MUM 0   0   2 1
      PED

      expect(attrs["KID"]).not_to have_key(:sex)
    end
  end

  describe "a pedigree that contradicts itself is refused, not repaired" do
    it "rejects a parent who is not in the file" do
      expect { ped("FAM1 KID GHOST 0 1 2\n") }
        .to raise_error(described_class::Error, /GHOST is not in the file/)
    end

    it "rejects a duplicated individual" do
      expect { ped("FAM1 KID 0 0 1 2\nFAM1 KID 0 0 1 2\n") }
        .to raise_error(described_class::Error, /appears more than once/)
    end

    it "rejects a father recorded female" do
      expect { ped("FAM1 KID DAD 0 1 2\nFAM1 DAD 0 0 2 1\n") }
        .to raise_error(described_class::Error, /father but is recorded female/)
    end

    it "rejects one individual as both parents" do
      expect { ped("FAM1 KID SAME SAME 1 2\nFAM1 SAME 0 0 1 1\n") }
        .to raise_error(described_class::Error, /both parents/)
    end

    it "rejects a short line rather than reading a column as another" do
      expect { ped("FAM1 KID 0 0 1\n") }
        .to raise_error(described_class::Error, /expected 6 columns/)
    end

    it "rejects an empty file" do
      expect { ped("# nothing but a comment\n") }
        .to raise_error(described_class::Error, /no individuals/)
    end
  end

  describe "families a PED can describe but a trio cannot" do
    it "labels a second affected child a sibling" do
      roles = ped(<<~PED).derive_roles
        FAM1 KID  DAD MUM 1 2
        FAM1 SIB  DAD MUM 2 1
        FAM1 DAD  0   0   1 1
        FAM1 MUM  0   0   2 1
      PED

      expect(roles["SIB"]).to eq(Sample::SIBLING)
      expect(roles["KID"]).to eq(Sample::PROBAND)
    end

    it "leaves every role nil when no single proband follows" do
      # Two affected non-founders, and nothing in the file says which is the
      # index case. A cohort of unrelated samples is a real submission and it has
      # no proband; guessing one would put a de novo call on the wrong person.
      roles = ped(<<~PED).derive_roles
        FAM1 A DAD MUM 1 2
        FAM1 B DAD MUM 2 2
        FAM1 DAD 0 0 1 1
        FAM1 MUM 0 0 2 1
      PED

      expect(roles).to eq({})
    end
  end
end
