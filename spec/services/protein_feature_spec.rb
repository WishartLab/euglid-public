require "rails_helper"

# UniProt's positional annotation, and the half of ACMG PM1 a catalog can answer
# (E5).
#
# The fixture is a real slice of the reviewed human proteome — the eight genes the
# NeWGS paper reports SNVs in, taken verbatim from UniProt's TSV stream — so the
# parser is exercised against the format it will actually meet, including the
# nested-semicolon note that a naive split would shred.
RSpec.describe "Protein features and PM1" do
  let(:fixture) { Rails.root.join("spec/fixtures/uniprot_published_genes.tsv").to_s }

  before { ProteinFeatureCatalog.load!(File.readlines(fixture)) }

  it "records the UniProt release it was loaded from (X4)" do
    ProteinFeatureCatalog.load!(File.readlines(fixture), release: "UniProt 2026_03")

    expect(ReferenceDataRelease.find_by!(source: ProteinFeatureCatalog::RELEASE_SOURCE).version)
      .to eq("UniProt 2026_03")
  end

  describe "parsing UniProt's TSV" do
    it "loads every feature type it declares" do
      expect(ProteinFeature.distinct.pluck(:feature_type))
        .to include("DOMAIN", "TRANSMEM", "MOTIF", "BINDING")
    end

    # Worth asserting rather than discovering later: two of the eight genes the
    # paper reports SNVs in — BCOR and CTNND2 — carry no positional annotation of
    # any kind in UniProt. PM1 can never fire for any variant in them, however the
    # thresholds are set, and that is a property of the catalog rather than of
    # this pipeline.
    it "leaves genes UniProt annotates positionally at all" do
      expect(ProteinFeature.distinct.pluck(:gene_symbol))
        .to contain_exactly("SCN2A", "STAB2", "SORCS2", "DST", "CFL2", "PPP2R5D")
      expect(ProteinFeature.where(gene_symbol: %w[BCOR CTNND2])).to be_empty
    end

    # The parser's one real hazard. UniProt joins features with "; " and joins a
    # feature's own attributes with "; " too, so a naive split shreds
    # `/note="Helical; Name=S5 of repeat II"` into two half-features.
    it "keeps a note that contains the separator intact" do
      helix = ProteinFeature.covering("SCN2A", 883).first

      expect(helix.feature_type).to eq(ProteinFeature::TRANSMEM)
      expect(helix.start_pos).to eq(880)
      expect(helix.end_pos).to eq(898)
      # "Helical" is on nearly every transmembrane note and says nothing a reader
      # needs; the name is the part that identifies the helix.
      expect(helix.name).to eq("S5 of repeat II")
      expect(helix.describe).to eq("transmembrane helix S5 of repeat II (880-898)")
    end

    it "records a single-residue feature as a one-long span" do
      single = ProteinFeature.where(feature_type: ProteinFeature::BINDING).first

      expect(single.start_pos).to eq(single.end_pos) if single
    end

    it "reloads rather than merging, so a removed feature stops being asserted" do
      ProteinFeature.create!(gene_symbol: "SCN2A", uniprot_accession: "Q99250",
                             feature_type: ProteinFeature::DOMAIN, name: "Retracted",
                             start_pos: 1, end_pos: 10, protein_length: 2005)

      ProteinFeatureCatalog.load!(File.readlines(fixture))

      expect(ProteinFeature.where(name: "Retracted")).to be_empty
    end
  end

  describe "PM1" do
    def assess(symbol, position)
      features = ProteinFeature.covering(symbol, position).map(&:to_payload)
      AcmgEvidence.assess({
        "typeseq" => "exonic", "effect" => "nonsynonymous SNV", "gene_symbol" => symbol,
        "gnomad_exome_all" => nil, "gnomad_genome_all" => nil,
        "protein_position" => position, "protein_features" => features
      })
    end

    # An active or binding site is a single residue annotated because of its
    # mechanism — the thing ACMG's own example ("active site of an enzyme") names.
    it "fires on an annotated active site" do
      ProteinFeature.create!(gene_symbol: "ENZYME", uniprot_accession: "X00002",
                             feature_type: ProteinFeature::ACTIVE_SITE,
                             name: "Proton acceptor", start_pos: 250, end_pos: 250,
                             protein_length: 500)

      pm1 = assess("ENZYME", 250).criteria.find { |c| c.code == "PM1" }

      expect(pm1).not_to be_nil
      expect(pm1.strength).to eq(:moderate)
      expect(pm1.why).to include("active site Proton acceptor")
      # Says what it did not check, rather than letting a reader assume the whole
      # criterion was applied.
      expect(pm1.why).to include("without benign variation")
    end

    # The finding that shaped E5. SCN2A p.Asn883His lands in a named pore-lining
    # transmembrane helix and the paper assigns it PM1 — but asserting on domain
    # membership fires on five of the paper's ten SNVs where the curators assigned
    # it to two, and at moderate strength that carries a candidate gene from VUS to
    # likely pathogenic. So the feature is recorded and PM1 is withheld.
    it "records a domain match without asserting PM1 from it" do
      assessment = assess("SCN2A", 883)

      expect(assessment.codes).not_to include("PM1")
      expect(assessment.not_evaluated["PM1"]).to include("S5 of repeat II")
      expect(assessment.not_evaluated["PM1"]).to include("domain membership alone is not PM1")
    end

    # The other variant the paper assigns PM1 to, and it is a different miss. Not a
    # threshold that could be loosened — PPP2R5D p.Glu198Lys is in no UniProt
    # feature of any type, so its PM1 is the hot-spot half, which needs a ClinVar
    # index keyed by protein change (tracker E4).
    it "declines on a residue in no annotated feature at all" do
      assessment = assess("PPP2R5D", 198)

      expect(assessment.codes).not_to include("PM1")
      expect(assessment.not_evaluated["PM1"]).to include("no annotated domain")
    end

    # The measurement itself, kept as an assertion so it cannot quietly stop being
    # true. Domain membership matches half the paper's SNVs; the curators assigned
    # PM1 to two.
    it "would over-assert on half the published SNVs if domain membership were enough" do
      published = { [ "PPP2R5D", 198 ] => true, [ "BCOR", 1105 ] => false,
                    [ "DST", 664 ] => false, [ "DST", 202 ] => false,
                    [ "SCN2A", 883 ] => true, [ "CFL2", 34 ] => false,
                    [ "SORCS2", 872 ] => false, [ "CTNND2", 263 ] => false,
                    [ "STAB2", 118 ] => false, [ "STAB2", 104 ] => false }

      in_a_feature = published.keys.count { |gene, pos| ProteinFeature.covering(gene, pos).exists? }
      assertable = published.keys.count do |gene, pos|
        ProteinFeature.covering(gene, pos).any?(&:assertable?)
      end

      expect(published.values.count(true)).to eq(2)   # what the curators assigned
      expect(in_a_feature).to eq(5)                   # what domain membership would fire
      expect(assertable).to eq(0)                     # what this pipeline asserts
    end

    # Three states, as everywhere else. A run where the stage never ran must not
    # look like a residue that was checked and found bare.
    it "distinguishes a residue nobody resolved from one that matched nothing" do
      never_ran = AcmgEvidence.assess({
        "typeseq" => "exonic", "effect" => "nonsynonymous SNV", "gene_symbol" => "SCN2A",
        "gnomad_exome_all" => nil, "gnomad_genome_all" => nil
      })

      expect(never_ran.not_evaluated["PM1"]).to include("no protein residue could be resolved")
      expect(assess("PPP2R5D", 198).not_evaluated["PM1"]).to include("no annotated domain")
    end

    # A site covering half the protein is a description of the molecule, not the
    # critical region PM1 means — so breadth disqualifies even an assertable type.
    it "withholds on a site too broad to be critical" do
      ProteinFeature.create!(gene_symbol: "WIDE", uniprot_accession: "X00001",
                             feature_type: ProteinFeature::BINDING, name: "Almost everything",
                             start_pos: 1, end_pos: 900, protein_length: 1_000)

      expect(assess("WIDE", 500).codes).not_to include("PM1")
    end
  end

  describe "the annotator" do
    let(:run) do
      job = Job.create!(job_type: :vcf_file, status: :running)
      AnalysisRun.create!(job: job, assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
                          annotation_provider: AnalysisRun::PROVIDER_NATIVE,
                          study_design: AnalysisRun::SINGLETON)
    end

    def plant(pos, payload)
      hash = Allele.canonical_hash(assembly_accession: run.assembly_accession,
                                   chromosome_accession: "NC_000002.12", pos: pos,
                                   ref: "A", alt: "G")
      allele = Allele.create!(assembly_accession: run.assembly_accession,
                              chromosome_accession: "NC_000002.12", chrom_label: "chr2",
                              pos: pos, end_pos: pos, ref: "A", alt: "G",
                              allele_hash: hash, variant_class: Allele::SNV)
      RunVariant.create!(analysis_run: run, allele: allele, first_pass_ordinal: 1)
      AlleleAnnotationWriter.new(run).merge!(allele.id => payload)
      allele
    end

    def payload_for(allele)
      AlleleAnnotation.find_by!(allele_id: allele.id, analysis_run_id: run.id,
                                source_key: AlleleAnnotation::NATIVE_SOURCE).payload
    end

    before do
      run.analysis_passes.create!(
        filter_set: FilterSet.create!(name: "t", version: 1, definition: { "all" => [] }),
        ordinal: 1, variant_count: 3, new_variant_count: 3
      )
    end

    # The residue has been sitting in ANNOVAR's per-transcript detail since the
    # consequence source was written, as an opaque string nothing parsed.
    it "reads the residue out of ANNOVAR's transcript detail" do
      allele = plant(100, "gene_symbol" => "SCN2A",
                          "transcript_consequences" => [ "SCN2A:NM_021007:exon15:c.A2647C:p.N883H" ])

      ProteinFeatureRunAnnotator.new(run).annotate!

      payload = payload_for(allele)
      expect(payload["protein_position"]).to eq(883)
      expect(payload["protein_features"].first).to include("type" => "TRANSMEM")
    end

    # Two isoforms numbering the same base differently. The residue and the
    # substitution must come from one transcript, and from ClinVar's where VEP named
    # it: the lowest number came from the short isoform, so PS1 and PM5 looked up a
    # residue ClinVar had never numbered.
    it "numbers the residue on MANE Select where VEP named it" do
      allele = plant(100, "gene_symbol" => "SCN2A", "vep_mane_select" => "NM_021007.3",
                          "transcript_consequences" => [
                            "SCN2A:NM_001040142.2:exon14:c.A2602C:p.N868H",
                            "SCN2A:NM_021007.3:exon15:c.A2647C:p.N883H"
                          ])

      ProteinFeatureRunAnnotator.new(run).annotate!

      payload = payload_for(allele)
      expect(payload).to include("protein_position" => 883, "protein_transcript" => "NM_021007.3",
                                 "protein_transcript_basis" => "MANE Select",
                                 "protein_ref" => "Asn", "protein_alt" => "His")
    end

    it "matches MANE across a version difference, and otherwise takes the lowest number" do
      mane = plant(100, "gene_symbol" => "SCN2A", "vep_mane_select" => "NM_021007.4",
                        "transcript_consequences" => [ "SCN2A:NM_001040142.2:exon14:c.A2602C:p.N868H",
                                                       "SCN2A:NM_021007.3:exon15:c.A2647C:p.N883H" ])
      fallback = plant(200, "gene_symbol" => "SCN2A",
                            "transcript_consequences" => [ "SCN2A:NM_021007.3:exon15:c.A2647C:p.N883H",
                                                           "SCN2A:NM_001040142.2:exon14:c.A2602C:p.N868H" ])

      ProteinFeatureRunAnnotator.new(run).annotate!

      expect(payload_for(mane)["protein_position"]).to eq(883)
      expect(payload_for(fallback)).to include("protein_position" => 868,
                                               "protein_transcript" => "NM_001040142.2",
                                               "protein_transcript_basis" => "lowest-numbered refGene transcript")
    end

    it "reads the three-letter form too" do
      allele = plant(100, "gene_symbol" => "SCN2A",
                          "transcript_consequences" => [ "SCN2A:NM_021007:exon15:c.A2647C:p.Asn883His" ])

      ProteinFeatureRunAnnotator.new(run).annotate!

      expect(payload_for(allele)["protein_position"]).to eq(883)
    end

    # Present-and-empty, not absent. PM1 reports "checked and matched nothing"
    # differently from "no residue could be resolved".
    it "writes an empty list for a residue that matched no feature" do
      allele = plant(100, "gene_symbol" => "PPP2R5D",
                          "transcript_consequences" => [ "PPP2R5D:NM_006245:exon5:c.G592A:p.E198K" ])

      ProteinFeatureRunAnnotator.new(run).annotate!

      payload = payload_for(allele)
      expect(payload).to have_key("protein_features")
      expect(payload["protein_features"]).to eq([])
    end

    it "leaves a non-coding variant with no residue at all" do
      allele = plant(100, "gene_symbol" => "SCN2A")

      ProteinFeatureRunAnnotator.new(run).annotate!

      expect(payload_for(allele)).not_to have_key("protein_position")
    end

    it "refuses to run at all when the catalog is empty" do
      ProteinFeature.delete_all

      expect { ProteinFeatureRunAnnotator.new(run).annotate! }
        .to raise_error(RunAnnotator::PreflightError, /rake protein_features:load/)
    end
  end
end
