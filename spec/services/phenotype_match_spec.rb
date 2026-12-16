require "rails_helper"

# The patient's phenotype meeting what a gene is known to cause.
#
# Two properties matter more than the matching itself. Expansion has to go *down*
# the ontology — a curator annotates a gene to "Epileptic spasms", not to
# "Seizure", so a literal reading of a clinician's terms silently drops the genes
# that matter most. And a match has to carry how specific it was, because PP4 asks
# for specificity and every patient with a seizure overlaps HP:0001250.
RSpec.describe PhenotypeMatch do
  # A three-level slice of HPO: Seizure -> Epileptic spasms -> Infantile spasms.
  # Real ids, so a reader can check them.
  let!(:seizure) do
    ReferenceTerm.create!(ontology: "HP", term_id: "HP:0001250", name: "Seizure",
                          payload: {})
  end
  let!(:spasms) do
    ReferenceTerm.create!(ontology: "HP", term_id: "HP:0011097", name: "Epileptic spasms",
                          synonyms: [ "Infantile spasms" ], payload: { "is_a" => [ "HP:0001250 ! Seizure" ] })
  end
  let!(:hypotonia) do
    ReferenceTerm.create!(ontology: "HP", term_id: "HP:0001252", name: "Hypotonia", payload: {})
  end

  def annotate(gene, term)
    ReferenceEvidenceRecord.create!(source: "hpo_gene_phenotype", record_key: "#{gene}:#{term}",
                                    gene_symbol: gene, phenotype_id: term)
  end

  describe "expanding the seeds" do
    # The whole reason this is not a set intersection. STXBP1 is annotated to the
    # specific term; the clinician wrote the general one.
    it "matches a gene annotated below the term the clinician recorded" do
      annotate("STXBP1", "HP:0011097")

      match = described_class.for_terms(%w[HP:0001250]).match(%w[STXBP1])

      expect(match).not_to be_nil
      expect(match.terms).to eq(%w[HP:0011097])
      # Not a term the submitter typed — reached by descending, which the payload
      # records so a reviewer can weigh it differently.
      expect(match.direct).to be(false)
    end

    it "marks a match on a term the submitter actually typed" do
      annotate("STXBP1", "HP:0011097")

      expect(described_class.for_terms(%w[HP:0011097]).match(%w[STXBP1]).direct).to be(true)
    end

    it "does not match a gene annotated to an unrelated branch" do
      annotate("COL1A1", "HP:0001252")

      expect(described_class.for_terms(%w[HP:0001250]).match(%w[COL1A1])).to be_nil
    end
  end

  describe "specificity" do
    # The number PP4 and ClinGen section 5A both read. A term carrying one gene is
    # a different claim from one carrying forty, and the caller — not this class —
    # decides where the line is.
    it "reports the gene count of the narrowest term matched" do
      annotate("STXBP1", "HP:0011097")
      annotate("SCN2A", "HP:0011097")
      annotate("STXBP1", "HP:0001250")
      5.times { |i| annotate("GENE#{i}", "HP:0001250") }

      match = described_class.for_terms(%w[HP:0001250]).match(%w[STXBP1])

      expect(match.terms).to match_array(%w[HP:0001250 HP:0011097])
      expect(match.min_genes_per_term).to eq(2)      # the spasms term, not the seizure one
    end

    it "names the matched terms so the evidence string can quote them" do
      annotate("STXBP1", "HP:0011097")

      expect(described_class.for_terms(%w[HP:0001250]).match(%w[STXBP1]).names)
        .to eq([ "Epileptic spasms" ])
    end
  end

  describe "a CNV spanning several genes" do
    it "matches on any gene under it" do
      annotate("CELF4", "HP:0011097")

      match = described_class.for_terms(%w[HP:0001250]).match(%w[NOPE1 CELF4 NOPE2])

      expect(match).not_to be_nil
    end
  end

  # "The patient has no recorded phenotype" and "the phenotype matched nothing"
  # are different answers, and every caller downstream reports them differently.
  it "returns no matcher at all for an empty term list" do
    expect(described_class.for_terms([])).to be_nil
    expect(described_class.for_terms([ "", "  " ])).to be_nil
  end
end
