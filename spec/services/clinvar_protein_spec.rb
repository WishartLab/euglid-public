require "rails_helper"

# ClinVar keyed by the residue a variant changes, and the three criteria that read
# it (E4).
#
# The fixture is a real slice of `variant_summary.txt.gz` — 81 rows, the residue
# windows around the NeWGS paper's published SNVs, with every column ClinVar
# ships. So the parser meets the format it will actually meet, and the criteria
# are answered from ClinVar's own classifications rather than from strings typed
# into this file.
RSpec.describe "ClinVar protein index" do
  let(:fixture) { Rails.root.join("spec/fixtures/clinvar_variant_summary_slice.txt").to_s }

  before { ClinvarProteinIndex.load!(fixture) }

  describe "loading" do
    # X4: the index records which weekly release it was built from, in the same
    # transaction, so a receipt can name it.
    it "records the release it was loaded from" do
      ClinvarProteinIndex.load!(fixture, release: "variant_summary dated 2026-10-20")

      release = ReferenceDataRelease.find_by!(source: ClinvarProteinIndex::RELEASE_SOURCE)
      expect(release).to have_attributes(version: "variant_summary dated 2026-10-20",
                                         sha256: Digest::SHA256.file(fixture).hexdigest)
      expect(release.record_count).to eq(ClinvarProteinChange.count)
    end

    it "keys ClinVar's own three-letter spelling by residue" do
      row = ClinvarProteinChange.at_residue("PPP2R5D", 200).pathogenic_side.first

      expect(row.ref_aa).to eq("Glu")
      expect(row.alt_aa).to eq("Lys")
      expect(row.change).to eq("p.Glu200Lys")
      expect(row.transcript).to start_with("NM_")
    end

    # The bug this spec exists to keep fixed. `\a` is the BELL character in Ruby,
    # not an anchor — the first load of the real file silently dropped every
    # "Likely pathogenic" and "Likely benign" row, 136,505 of them, and reported a
    # clean-looking total.
    it "classifies the likely-* terms rather than dropping them" do
      expect(ClinvarProteinChange.normalize("Likely pathogenic")).to eq("likely_pathogenic")
      expect(ClinvarProteinChange.normalize("Likely benign")).to eq("likely_benign")
      expect(ClinvarProteinChange.normalize("Pathogenic/Likely pathogenic")).to eq("pathogenic")
      expect(ClinvarProteinChange.normalize("Conflicting classifications of pathogenicity"))
        .to eq("conflicting")
      # Neither a statement about damage nor a classification any rule reads.
      expect(ClinvarProteinChange.normalize("drug response")).to be_nil
      expect(ClinvarProteinChange.normalize("not provided")).to be_nil
    end

    it "keeps only missense, not nonsense or frameshift" do
      expect(ClinvarProteinChange.where("alt_aa = 'Ter' OR ref_aa = 'Ter'")).to be_empty
      expect(ClinvarProteinChange.pluck(:ref_aa).uniq).to all(match(/\A[A-Z][a-z]{2}\z/))
    end

    it "records the review stars the criteria are gated on" do
      expect(ClinvarProteinChange.where.not(review_stars: nil)).to be_present
    end
  end

  describe "PS1 and PM5" do
    def assess(symbol, position, ref, alt, residue: nil, **extra)
      payload = {
        "typeseq" => "exonic", "effect" => "nonsynonymous SNV", "gene_symbol" => symbol,
        "gnomad_exome_all" => nil, "gnomad_genome_all" => nil,
        "protein_position" => position, "protein_ref" => ref, "protein_alt" => alt
      }.merge(extra)
      payload["clinvar_residue"] = residue || evidence(symbol, position, payload)
      AcmgEvidence.assess(payload)
    end

    # The same shape ClinvarProteinRunAnnotator writes, built here so the criteria
    # are exercised against the catalog rather than against a literal.
    def evidence(symbol, position, payload)
      nearby = ClinvarProteinChange.where(gene_symbol: symbol,
                                          protein_position: (position - 5)..(position + 5)).to_a
      rows = nearby.select { |r| r.protein_position == position }
      same, other = rows.partition do |r|
        r.ref_aa == payload["protein_ref"] && r.alt_aa == payload["protein_alt"]
      end
      same = same.reject { |r| r.variation_id.to_s == payload["clinvar_variation_id"].to_s }
      { "at_residue" => rows.size, "pathogenic_at_residue" => rows.count(&:pathogenic_side?),
        "benign_at_residue" => rows.count(&:benign_side?), "conflicting_at_residue" => 0,
        "window" => 5, "pathogenic_in_window" => nearby.count(&:pathogenic_side?),
        "benign_in_window" => nearby.count(&:benign_side?),
        "same_change" => same.map(&:to_payload), "other_changes" => other.map(&:to_payload),
        "transcript_agrees" => nil }
    end

    # Both criteria are defined over a missense change *of the variant being
    # assessed*, and neither checked that. Everything the residue lookup returns
    # describes ClinVar's side of the comparison; whether our own variant
    # substitutes an amino acid is a separate fact.
    #
    # Found on real data: six of fifteen residue-resolved candidates on chr21 of a
    # healthy trio are synonymous. None had a ClinVar entry at the residue, so
    # nothing fired — the path was live and untravelled.
    describe "the variant's own change has to be missense" do
      it "does not fire PM5 on a synonymous change at a pathogenic residue" do
        # PPP2R5D residue 200 carries a pathogenic missense. A synonymous variant
        # at the same residue used to collect the whole of `other_changes` and
        # report moderate evidence of pathogenicity for a variant that does not
        # alter the protein.
        assessment = assess("PPP2R5D", 200, "Glu", "Glu")

        expect(assessment.codes).not_to include("PM5")
        expect(assessment.not_evaluated["PM5"]).to match(/defined over a missense change/)
        expect(assessment.not_evaluated["PM5"]).to match(/leaves the residue unchanged/)
      end

      it "does not fire PM5 where the variant makes no substitution at all" do
        # A frameshift reaches here with a residue and no ref/alt: ProteinFeature
        # RunAnnotator resolves the position and declines the change, which PS1 and
        # PM5 must read as "not a missense change" rather than as a missing lookup.
        assessment = assess("PPP2R5D", 200, nil, nil)

        expect(assessment.codes).not_to include("PM5")
        expect(assessment.not_evaluated["PM5"]).to match(/does not make an amino acid substitution/)
      end

      it "still fires PM5 for a genuine missense change at that residue" do
        # The guard must not cost the criterion its actual job.
        assessment = assess("PPP2R5D", 200, "Glu", "Gly")

        expect(assessment.codes).to include("PM5")
      end

      it "declines PS1 for the same reason, though it was safe by construction" do
        # The index holds missense rows, where ref and alt differ, so a synonymous
        # change could never have matched `same_change`. Stated explicitly rather
        # than left to depend on what the catalog happens to contain.
        assessment = assess("PPP2R5D", 200, "Glu", "Glu")

        expect(assessment.codes).not_to include("PS1")
        expect(assessment.not_evaluated["PS1"]).to match(/defined over a missense change/)
      end
    end

    it "fires PS1 on the same amino acid change already called pathogenic" do
      ps1 = assess("PPP2R5D", 200, "Glu", "Lys").criteria.find { |c| c.code == "PS1" }

      expect(ps1).not_to be_nil
      expect(ps1.strength).to eq(:strong)
      expect(ps1.why).to include("p.Glu200Lys")
      # ACMG's caveat, stated rather than silently unchecked.
      expect(ps1.why).to include("splicing")
    end

    # PS1 is "same amino acid change as a previously established pathogenic
    # variant" — a *different* variant reaching the same substitution. If the
    # match is this allele's own ClinVar record, the evidence is ClinVar's
    # classification of it, which PP5 already reads.
    it "does not fire PS1 from the allele's own ClinVar record" do
      own = ClinvarProteinChange.at_residue("PPP2R5D", 200).pathogenic_side.first

      assessment = assess("PPP2R5D", 200, "Glu", "Lys",
                          "clinvar_variation_id" => own.variation_id)

      expect(assessment.codes).not_to include("PS1")
      expect(assessment.not_evaluated["PS1"]).to include("no other variant producing")
    end

    it "fires PM5 on a different pathogenic change at the same residue" do
      pm5 = assess("PPP2R5D", 200, "Glu", "Trp").criteria.find { |c| c.code == "PM5" }

      expect(pm5).not_to be_nil
      expect(pm5.strength).to eq(:moderate)
      expect(pm5.why).to include("p.Glu200Lys")
    end

    # ACMG makes them alternatives. Stacking strong on moderate out of one lookup
    # would spend the same fact twice.
    it "withholds PM5 when PS1 already fired" do
      assessment = assess("PPP2R5D", 200, "Glu", "Lys")

      expect(assessment.codes).to include("PS1")
      expect(assessment.codes).not_to include("PM5")
      expect(assessment.not_evaluated["PM5"]).to include("which is PS1")
    end

    it "reports the two ways the lookup can be missing differently" do
      no_stage = AcmgEvidence.assess({
        "typeseq" => "exonic", "effect" => "nonsynonymous SNV", "gene_symbol" => "PPP2R5D",
        "gnomad_exome_all" => nil, "gnomad_genome_all" => nil, "protein_position" => 200
      })
      no_residue = AcmgEvidence.assess({
        "typeseq" => "exonic", "effect" => "nonsynonymous SNV", "gene_symbol" => "PPP2R5D",
        "gnomad_exome_all" => nil, "gnomad_genome_all" => nil
      })

      expect(no_stage.not_evaluated["PS1"]).to include("was not consulted")
      expect(no_residue.not_evaluated["PS1"]).to include("no protein residue")
    end

    # A single submitter with no assertion criteria is not "a known pathogenic
    # variant", and PS1 is strong evidence.
    it "holds PS1 to the same review bar PP5 uses" do
      weak = { "at_residue" => 1, "pathogenic_at_residue" => 1, "benign_at_residue" => 0,
               "conflicting_at_residue" => 0, "window" => 5, "pathogenic_in_window" => 1,
               "benign_in_window" => 0, "other_changes" => [], "transcript_agrees" => nil,
               "same_change" => [ { "variation_id" => 1, "change" => "p.Glu200Lys",
                                    "classification" => "pathogenic",
                                    "significance" => "Pathogenic", "stars" => 0 } ] }

      assessment = assess("PPP2R5D", 200, "Glu", "Lys", residue: weak)

      expect(assessment.codes).not_to include("PS1")
      expect(assessment.not_evaluated["PS1"]).to include("review star")
    end
  end

  describe "PM1's hot-spot half" do
    def hotspot(symbol, position)
      nearby = ClinvarProteinChange.where(gene_symbol: symbol,
                                          protein_position: (position - 5)..(position + 5)).to_a
      AcmgEvidence.assess({
        "typeseq" => "exonic", "effect" => "nonsynonymous SNV", "gene_symbol" => symbol,
        "gnomad_exome_all" => nil, "gnomad_genome_all" => nil,
        "protein_position" => position, "protein_ref" => "Glu", "protein_alt" => "Lys",
        "clinvar_residue" => {
          "at_residue" => 0, "pathogenic_at_residue" => 0, "benign_at_residue" => 0,
          "conflicting_at_residue" => 0, "window" => 5,
          "pathogenic_in_window" => nearby.count(&:pathogenic_side?),
          "benign_in_window" => nearby.count(&:benign_side?),
          "same_change" => [], "other_changes" => [], "transcript_agrees" => nil
        }
      })
    end

    # The finding that made the hot spot regional. The paper assigns PM1 to
    # PPP2R5D p.Glu198Lys, and residue 198 has **no ClinVar entry at all** — but
    # 197, 200, 201, 203, 207 and 209 do. A per-residue rule fires on neither of
    # the two variants the curators assigned PM1 to.
    it "fires on a residue inside a pathogenic cluster that has no entry itself" do
      expect(ClinvarProteinChange.at_residue("PPP2R5D", 198)).to be_empty

      pm1 = hotspot("PPP2R5D", 198).criteria.find { |c| c.code == "PM1" }

      expect(pm1).not_to be_nil
      expect(pm1.why).to include("mutational hot spot")
      expect(pm1.why).to include("within 5 residues")
      # The honesty this rule ships with: the numbers were chosen knowing the
      # answer on ten cases.
      expect(pm1.why).to include("calibrated")
    end

    it "withholds where the cluster also carries benign variation" do
      assessment = hotspot("STAB2", 104)

      expect(assessment.codes).not_to include("PM1")
    end

    it "withholds where there is no cluster" do
      assessment = hotspot("CTNND2", 263)

      expect(assessment.codes).not_to include("PM1")
    end
  end
end
