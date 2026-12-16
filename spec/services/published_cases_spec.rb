require "rails_helper"

# The twelve variants the NeWGS study published, run through the suggester.
#
# Ambrose et al., *Neurol Genet* 2025;11:e200232 (doi:10.1212/NXG.0000000000200232),
# eTable 2 (10 SNVs) and eTable 3 (2 CNVs). Every input below is a column of those
# tables and nothing else — this is the whole point of the fixture. Reaching for a
# pLI or a ClinVar record the paper did not publish, to make a criterion fire,
# would be fitting the classifier to twelve cases and would tell nobody anything.
#
# `acmg_evidence_spec.rb` tests each rule in isolation against inputs chosen to
# exercise it. This asks the only question that spec cannot: given what a group of
# clinical geneticists had in front of them, does the suggester propose what they
# assigned?
#
# **It mostly does not, and the disagreements are the deliverable.** Each one is
# recorded below with its reason and, where there is one, the tracker item that
# would close it. A test that merely counted agreements would have been passable
# by loosening thresholds; this one fails if a divergence disappears without the
# record being updated, which is the behaviour worth having.
#
# Mapping decisions, all of them visible so they can be argued with:
#
#   * eTable 2's SIFT column carries "Deleterious"/"Tolerated" and also "Benign"
#     and "Uncertain", which are not SIFT's own vocabulary. Deleterious -> D,
#     Tolerated and Benign -> T, Uncertain -> no call, NR/NA -> field absent.
#   * PolyPhen-2 "Probably Damaging" and "Damaging" -> D, "Benign" -> B.
#   * MutationTaster "Disease causing" -> D, "Polymorphism" -> N.
#   * A gnomAD cell of "0" means the allele was looked up and not found, which is
#     present-and-null here, not a missing key. The distinction is the whole basis
#     of PM2 (see AcmgEvidence): a key that is absent because no source ran is not
#     evidence of rarity. Cells like "2/1432280" become that ratio.
#   * "Conservation in species 9/9" has no bulk equivalent and is left out rather
#     than translated into a phyloP score nobody measured.
#   * Every patient had the cohort's phenotype, neonatal encephalopathy, so a
#     phenotype is recorded: the phenotype stage's key is present, with no overlap
#     with the gene, because eTable 2 publishes none. Since 3 December 2026 PS2 is
#     weighed by how well the phenotype fits the gene (ClinGen's de novo
#     recommendation), so a phenotype with no published fit earns no de novo
#     points; that is recorded below as a gap in the inputs, like ClinVar's.
#   * The **residue number** is published — it is inside eTable 2's own variant
#     column, `c.2647A>C (p.Asn883His)` — so it is a fixture input like any other,
#     and UniProt features are resolved from it the way a real run would (E5). The
#     catalog is a real slice of the reviewed human proteome, not a hand-written
#     span.
RSpec.describe "The published NeWGS cases" do
  # Divergence reasons, named so the same cause reads identically everywhere it
  # occurs and a reader can count causes rather than rows.
  NEEDS_MECHANISM = "BP1 needs per-gene mechanism curation — whether missense is a known " \
                    "disease mechanism in this gene — which no bulk source supplies".freeze
  NO_CLINVAR_COLUMN = "PP5 is computed by the pipeline and fires on real runs, but eTable 2 " \
                      "publishes no ClinVar column, so the fixture carries no record to read".freeze
  NO_CONSTRAINT_COLUMN = "PVS1 requires dosage curation or a constraint score to establish " \
                         "loss of function as the mechanism. eTable 2 publishes neither, and " \
                         "asserting PVS1 from the consequence alone is the single most common " \
                         "way a benign truncation becomes a reportable finding".freeze
  # The one place the suggester contradicts the paper on inputs they share rather
  # than on inputs the paper did not publish. 1,308 alleles in 1.6 million is
  # 8.1e-4 — eighty times the pipeline's PM2 ceiling, and not what "absent or at
  # extremely low frequency" describes. The paper's own functional work later
  # reclassified this variant to benign, so the disagreement points the same way
  # the evidence eventually did.
  PM2_TOO_COMMON = "gnomAD allele frequency 8.1e-4 is above the pipeline's 1e-4 ceiling " \
                   "for PM2. This is a disagreement about the criterion, not a missing " \
                   "input".freeze
  # Since 2 December 2026 PP3 and BP4 read one calibrated missense tool, REVEL
  # (Pejaver et al. 2022), instead of a vote. eTable 4 publishes REVEL for the
  # DST, CTNND2 and SORCS2 variants only, and the fixture carries exactly those.
  NO_REVEL_COLUMN = "PP3 and BP4 read REVEL on ClinGen's calibration, and the paper publishes " \
                    "no REVEL score for this variant (eTable 4 covers DST, CTNND2 and SORCS2)".freeze
  NO_PHENOTYPE_FIT = "PS2 is weighed by how well the patient's phenotype fits the gene (ClinGen's de novo " \
                     "recommendation), and the paper publishes no such fit, so no de novo points are awarded".freeze
  # Criteria the pipeline proposes that the curators did not assign.
  PAPER_OWN_REVEL = "eTable 4 reports REVEL 0.26 and labels it \"Benign (supporting)\"; that is " \
                    "BP4 at supporting in ClinGen's calibration, which the curators did not apply".freeze

  # eTable 2. `published` is the paper's own criteria list, verbatim.
  SNV_CASES = [
    {
      id: "NEWGS5 PPP2R5D c.592G>A (p.Glu198Lys), de novo",
      published: %w[PP3 PP5 PM1 PM2 PS2], published_class: "Pathogenic",
      inheritance: "de_novo",
      protein_ref: "Glu", protein_alt: "Lys",
      protein_position: 198,
      payload: { "gene_symbol" => "PPP2R5D", "effect" => "nonsynonymous SNV",
                 "sift_pred" => "D", "polyphen2_hdiv_pred" => "D",
                 "mutationtaster_pred" => "D",
                 "gnomad_exome_all" => nil, "gnomad_genome_all" => nil },
      expected: %w[PM1 PM2], expected_class: :uncertain_significance,
      divergences: { "PP3" => NO_REVEL_COLUMN, "PP5" => NO_CLINVAR_COLUMN, "PS2" => NO_PHENOTYPE_FIT }
    },
    {
      id: "NEWGS7 BCOR c.3315C>G (p.Tyr1105*), de novo",
      published: %w[PM2 PS2 PVS1], published_class: "Pathogenic",
      inheritance: "de_novo",
      protein_ref: "Tyr", protein_alt: "Ter",
      protein_position: 1105,
      payload: { "gene_symbol" => "BCOR", "effect" => "stopgain",
                 "mutationtaster_pred" => "D",
                 "gnomad_exome_all" => nil, "gnomad_genome_all" => nil },
      expected: %w[PM2], expected_class: :uncertain_significance,
      divergences: { "PVS1" => NO_CONSTRAINT_COLUMN, "PS2" => NO_PHENOTYPE_FIT }
    },
    {
      id: "NEWGS10 DST c.1990C>T (p.Arg664Cys), maternal",
      published: %w[PM2], published_class: "VUS",
      inheritance: "inherited",
      protein_ref: "Arg", protein_alt: "Cys",
      protein_position: 664,
      payload: { "gene_symbol" => "DST", "effect" => "nonsynonymous SNV",
                 "polyphen2_hdiv_pred" => "D", "mutationtaster_pred" => "D",
                 "revel_score" => 0.46,
                 "gnomad_exome_all" => nil, "gnomad_genome_all" => nil },
      expected: %w[PM2], expected_class: :uncertain_significance, divergences: {}
    },
    {
      id: "NEWGS10 DST c.604C>A (p.Gln202Lys), paternal",
      published: %w[PM2], published_class: "VUS",
      inheritance: "inherited",
      protein_ref: "Gln", protein_alt: "Lys",
      protein_position: 202,
      payload: { "gene_symbol" => "DST", "effect" => "nonsynonymous SNV",
                 "mutationtaster_pred" => "D",
                 "revel_score" => 0.57,
                 "gnomad_exome_all" => nil, "gnomad_genome_all" => nil },
      expected: %w[PM2], expected_class: :uncertain_significance, divergences: {}
    },
    {
      id: "NEWGS12 SCN2A c.2647A>C (p.Asn883His), de novo",
      published: %w[PM1 PM2 PS2], published_class: "Likely Pathogenic",
      inheritance: "de_novo",
      protein_ref: "Asn", protein_alt: "His",
      protein_position: 883,
      payload: { "gene_symbol" => "SCN2A", "effect" => "nonsynonymous SNV",
                 "sift_pred" => "D", "mutationtaster_pred" => "D",
                 "gnomad_exome_all" => nil, "gnomad_genome_all" => nil },
      expected: %w[PM1 PM2], expected_class: :uncertain_significance,
      divergences: { "PS2" => NO_PHENOTYPE_FIT }
    },
    {
      id: "NEWGS13 CFL2 c.100_103del (p.Lys34*), biparental",
      published: %w[PP5 PM2 PVS1], published_class: "Pathogenic",
      inheritance: "inherited",
      protein_ref: "Lys", protein_alt: "Ter",
      protein_position: 34,
      payload: { "gene_symbol" => "CFL2", "effect" => "frameshift deletion",
                 "mutationtaster_pred" => "D",
                 "gnomad_exome_all" => nil, "gnomad_genome_all" => nil },
      expected: %w[PM2], expected_class: :uncertain_significance,
      divergences: { "PVS1" => NO_CONSTRAINT_COLUMN, "PP5" => NO_CLINVAR_COLUMN }
    },
    {
      id: "NEWGS08 SORCS2 c.2614C>T (p.Pro872Ser), de novo",
      published: %w[PM2 PS2], published_class: "VUS",
      inheritance: "de_novo",
      protein_ref: "Pro", protein_alt: "Ser",
      protein_position: 872,
      payload: { "gene_symbol" => "SORCS2", "effect" => "nonsynonymous SNV",
                 "mutationtaster_pred" => "D", "revel_score" => 0.46,
                 "gnomad_exome_all" => nil, "gnomad_genome_all" => nil },
      expected: %w[PM2], expected_class: :uncertain_significance, divergences: { "PS2" => NO_PHENOTYPE_FIT }
    },
    {
      id: "NEWGS16 CTNND2 c.788C>T (p.Pro263Leu), de novo",
      published: %w[PM2 PS2], published_class: "VUS",
      inheritance: "de_novo",
      protein_ref: "Pro", protein_alt: "Leu",
      protein_position: 263,
      payload: { "gene_symbol" => "CTNND2", "effect" => "nonsynonymous SNV",
                 "sift_pred" => "T", "mutationtaster_pred" => "D", "revel_score" => 0.26,
                 "gnomad_exome_all" => nil, "gnomad_genome_all" => nil },
      expected: %w[BP4 PM2], expected_class: :uncertain_significance, divergences: { "PS2" => NO_PHENOTYPE_FIT },
      extras: { "BP4" => PAPER_OWN_REVEL }
    },
    {
      id: "NEWGS14 STAB2 c.353C>T (p.Ser118Leu), maternal",
      published: %w[BP1 PM2], published_class: "VUS",
      inheritance: "inherited",
      protein_ref: "Ser", protein_alt: "Leu",
      protein_position: 118,
      payload: { "gene_symbol" => "STAB2", "effect" => "nonsynonymous SNV",
                 "sift_pred" => "D", "polyphen2_hdiv_pred" => "B",
                 "mutationtaster_pred" => "N",
                 "gnomad_exome_all" => 2.0 / 1_432_280, "gnomad_genome_all" => nil },
      expected: %w[PM2], expected_class: :uncertain_significance,
      divergences: { "BP1" => NEEDS_MECHANISM }
    },
    {
      id: "NEWGS14 STAB2 c.311G>A (p.Arg104His), paternal",
      published: %w[BP1 BP4 PM2], published_class: "Likely Benign",
      inheritance: "inherited",
      protein_ref: "Arg", protein_alt: "His",
      protein_position: 104,
      payload: { "gene_symbol" => "STAB2", "effect" => "nonsynonymous SNV",
                 "sift_pred" => "T", "polyphen2_hdiv_pred" => "B",
                 "mutationtaster_pred" => "N",
                 "gnomad_exome_all" => 1308.0 / 1_613_634, "gnomad_genome_all" => nil },
      expected: %w[], expected_class: :uncertain_significance,
      divergences: { "BP1" => NEEDS_MECHANISM, "BP4" => NO_REVEL_COLUMN, "PM2" => PM2_TOO_COMMON }
    }
  ].freeze

  # The eight genes' real UniProt rows and the real ClinVar residue windows around
  # each published variant, so PM1, PS1 and PM5 are answered by the same catalogs a
  # run would use rather than by values typed into this file.
  before do
    ProteinFeatureCatalog.load!(File.readlines(Rails.root.join("spec/fixtures/uniprot_published_genes.tsv")))
    ClinvarProteinIndex.load!(Rails.root.join("spec/fixtures/clinvar_variant_summary_slice.txt").to_s)
  end

  # The shape ClinvarProteinRunAnnotator writes, rebuilt from the catalog.
  def clinvar_residue_for(symbol, position, ref, alt)
    window = 5
    nearby = ClinvarProteinChange.where(gene_symbol: symbol,
                                        protein_position: (position - window)..(position + window)).to_a
    rows = nearby.select { |r| r.protein_position == position }
    same, other = rows.partition { |r| r.ref_aa == ref && r.alt_aa == alt }
    { "at_residue" => rows.size, "pathogenic_at_residue" => rows.count(&:pathogenic_side?),
      "benign_at_residue" => rows.count(&:benign_side?),
      "conflicting_at_residue" => rows.count { |r| r.classification == "conflicting" },
      "window" => window, "pathogenic_in_window" => nearby.count(&:pathogenic_side?),
      "benign_in_window" => nearby.count(&:benign_side?),
      "same_change" => same.map(&:to_payload), "other_changes" => other.map(&:to_payload),
      "transcript_agrees" => nil }
  end

  SNV_CASES.each do |kase|
    describe kase[:id] do
      let(:assessment) do
        gene = kase[:payload]["gene_symbol"]
        position = kase[:protein_position]
        features = ProteinFeature.covering(gene, position).map(&:to_payload)
        residue = clinvar_residue_for(gene, position, kase[:protein_ref], kase[:protein_alt])
        AcmgEvidence.assess(
          kase[:payload].merge("typeseq" => "exonic", "phenotype_match" => nil,
                               "protein_position" => position,
                               "protein_ref" => kase[:protein_ref],
                               "protein_alt" => kase[:protein_alt],
                               "protein_features" => features,
                               "clinvar_residue" => residue),
          inheritance: kase[:inheritance]
        )
      end

      it "proposes #{kase[:expected].sort.join(' ')}" do
        expect(assessment.all_codes.sort).to eq(kase[:expected].sort)
      end

      it "combines them to #{kase[:expected_class]}" do
        expect(assessment.classification).to eq(kase[:expected_class])
      end

      # The assertion that keeps the record honest. Every published criterion the
      # suggester did not propose must appear in the divergence list above — so a
      # change that starts firing one of them fails here until somebody deletes
      # the excuse, and a change that stops firing one cannot hide in a passing
      # suite either.
      it "diverges from the published set only where recorded" do
        expect(kase[:published].sort - assessment.all_codes.sort)
          .to eq(kase[:divergences].keys.sort)
      end

      # And the pipeline must not invent criteria the curators did not assign,
      # beyond the ones recorded with their reason.
      it "proposes nothing the paper did not, except where recorded" do
        expect((assessment.all_codes - kase[:published]).sort).to eq(kase.fetch(:extras, {}).keys.sort)
      end
    end
  end

  # eTable 3. Both CNVs are de novo deletions found in no population database, and
  # both were classified VUS on 1A/3A plus sections a human weighed.
  CNV_CASES = [
    { id: "NEWGS11 CELF4 chr18:34,699,615-34,836,543 del (136,929 bp), de novo",
      published: %w[1A 2G 3A 4C 5A], published_class: "VUS",
      # 2G is "overlaps an established benign CNV, but includes additional genomic
      # material" (Riggs et al. 2020, Table 1) — odd beside the paper's own "not
      # found" in DGV, DECIPHER and gnomAD-SV, and a statement about a benign map
      # the fixture does not carry because eTable 3 does not publish one. It
      # carries 0 points either way, so its absence changes the score by nothing
      # and the classification not at all.
      unscored: %w[2G 4C] },
    { id: "NEWGS15 ASTN1 chr1:176,933,985-176,934,334 del (350 bp), de novo",
      published: %w[1A 3A 4C 5A], published_class: "VUS",
      unscored: %w[4C] }
  ].freeze

  CNV_CASES.each do |kase|
    describe kase[:id] do
      let(:score) do
        ClingenCnvScore.assess(
          { "cnv_kind" => ClingenCnvScore::LOSS, "cnv_gene_count" => 1,
            # "Not found" in DGV, DECIPHER and gnomAD SV — looked up in three
            # databases and absent from all of them, which is a value, not a gap.
            "cnv_population_frequency" => nil,
            "cnv_clingen_dosage_regions" => [] },
          inheritance: "de_novo"
        )
      end

      # Same classification, the same code. The curators assigned 5A — de novo,
      # weighed on section 4's 4A-4D scale by the phenotype — and cited 4C for the
      # reported cases. The fixture records no phenotype for the patient, because
      # eTable 3 publishes none, so the pipeline weighs 5A at the 4C weight as a
      # floor (0.15) and says in the section's own text that a human can raise it.
      # That is the automation stopping where the standard says a curator takes
      # over, rather than guessing at the phenotype half.
      it "reaches the paper's VUS, scoring de novo at the floor a human can raise" do
        expect(score.total).to eq(0.15)
        expect(score.classification).to eq(:uncertain_significance)
        # 1A, 3A and 5A are the paper's own, reproduced from the published inputs.
        expect(score.sections.map(&:code)).to eq(%w[1A 3A 5A])
      end

      it "scores every published section except the ones it cannot" do
        scored = score.sections.map(&:code)
        expect(kase[:published] - scored - kase[:unscored]).to be_empty
      end

      # Sections 4 and 5 are where the paper's 4C and 5A came from, and both are
      # clinical judgements the standard reserves for a curator — 4 weighs
      # reported cases against *this* patient's phenotype, 5A needs the phenotype
      # itself, which this fixture does not carry.
      #
      # Recording them as reserved is the correct answer, and it is a different
      # statement from scoring them zero: 0.00 with two sections outstanding is
      # not the same claim as 0.00 outright, and on these two CNVs the difference
      # is the whole classification.
      it "reserves for a human exactly the sections the curators supplied" do
        expect(score.not_evaluated.keys).to include("4", "5")
      end
    end
  end

  # The summary the whole file exists to produce, written as an assertion so it
  # cannot drift out of date the way a comment would.
  #
  # Five of ten reproduced exactly when E4 landed the ClinVar residue index.
  # Since 2 December 2026 PP3 and BP4 read REVEL on ClinGen's calibration, which
  # the paper prints for three of the ten variants, and since 3 December PS2 is
  # weighed by the phenotype's fit to the gene, which the paper does not publish:
  # every de novo case loses PS2 for that missing input, and PPP2R5D and SCN2A
  # fall to uncertain. Both DST variants still match outright.
  #
  # The split is the useful result: a bare 2/10 would suggest the suggester is
  # wrong eight times, and it disagrees with the curators on the evidence twice
  # (STAB2's PM2, CTNND2's BP4); every other gap is an input the paper did not print.
  it "reproduces 2 of 10 published criteria sets; its 14 gaps have 6 causes, and it adds 1 criterion" do
    exact = SNV_CASES.count { |kase| kase[:divergences].empty? && kase.fetch(:extras, {}).empty? }
    expect(exact).to eq(2)

    expect(SNV_CASES.flat_map { |kase| kase[:divergences].values }.tally).to eq(
      # A criterion this pipeline declines to compute at all, and says so.
      NEEDS_MECHANISM => 2,        # both STAB2 variants
      # Inputs the paper does not publish. The pipeline computes them on a real
      # run; the fixture cannot carry what the paper did not print.
      NO_CLINVAR_COLUMN => 2,      # PPP2R5D, CFL2
      NO_CONSTRAINT_COLUMN => 2,   # BCOR, CFL2
      NO_REVEL_COLUMN => 2,        # PPP2R5D, STAB2 p.Arg104His
      NO_PHENOTYPE_FIT => 5,       # every de novo case
      # And one real disagreement, on a variant the paper itself later
      # reclassified in the direction this pipeline was already pointing.
      PM2_TOO_COMMON => 1
    )
    expect(SNV_CASES.flat_map { |kase| kase.fetch(:extras, {}).values }).to eq([ PAPER_OWN_REVEL ])
  end
end
