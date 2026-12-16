require "rails_helper"

# The HPO hierarchy here is a miniature of the real one, built by hand so the
# expansion behaviour is legible:
#
#   HP:0000001 (root, not a seed)
#     HP:0001250 Seizure                     <- seed
#       HP:0011097 Epileptic spasm           <- seed AND a child of Seizure
#         HP:0032794 Atypical spasm          (descendant only)
#       HP:0002133 Status epilepticus        (descendant only)
#     HP:0001298 Encephalopathy              <- seed
#       HP:0200134 Epileptic encephalopathy  <- both a seed and a child, via TWO
#                                               parents (Seizure + Encephalopathy)
#   HP:0004337 Amino acid metabolism         <- seed with no descendants
#   HP:0100022 Abnormal movement             (unrelated branch, must not appear)
RSpec.describe GenePanelBuilder do
  # is_a as the loader writes it: a bare string for one parent, an array for
  # several. Both shapes have to survive the closure walk.
  def term(id, name, parents)
    payload = case parents.size
    when 0 then {}
    when 1 then { "is_a" => "#{parents.first} ! whatever" }
    else { "is_a" => parents.map { |p| "#{p} ! whatever" } }
    end
    ReferenceTerm.create!(ontology: "HP", term_id: id, name: name, payload: payload)
  end

  def annotate(gene, hpo, gene_id: nil, disease: "OMIM:000001")
    ReferenceEvidenceRecord.create!(
      source: "hpo_gene_phenotype",
      record_key: SecureRandom.hex(16),
      gene_symbol: gene, gene_id: gene_id, phenotype_id: hpo, disease_id: disease,
      payload: { "hpo_id" => hpo, "gene_symbol" => gene }
    )
  end

  before do
    term("HP:0000001", "All", [])
    term("HP:0001250", "Seizure", [ "HP:0000001" ])
    term("HP:0001298", "Encephalopathy", [ "HP:0000001" ])
    term("HP:0011097", "Epileptic spasm", [ "HP:0001250" ])
    term("HP:0032794", "Atypical spasm", [ "HP:0011097" ])
    term("HP:0002133", "Status epilepticus", [ "HP:0001250" ])
    term("HP:0200134", "Epileptic encephalopathy", [ "HP:0001250", "HP:0001298" ])
    term("HP:0004337", "Amino acid metabolism", [ "HP:0000001" ])
    term("HP:0100022", "Abnormal movement", [ "HP:0000001" ])

    annotate("SCN1A", "HP:0001250", gene_id: "6323")
    annotate("SCN1A", "HP:0011097")
    annotate("KCNQ2", "HP:0200134")
    annotate("STXBP1", "HP:0032794")       # reachable only two levels down
    annotate("ALDH7A1", "HP:0004337")
    annotate("DYT1", "HP:0100022")         # unrelated branch
  end

  let(:seeds) { %w[HP:0001250 HP:0001298 HP:0004337] }

  def build(expand: true, terms: seeds)
    described_class.from_hpo(slug: "test_panel", name: "Test", terms: terms,
                             expand_descendants: expand)
  end

  it "walks the hierarchy down from each seed" do
    result = build

    expect(result.panel.gene_symbols).to match_array(%w[SCN1A KCNQ2 STXBP1 ALDH7A1])
    expect(result.terms_expanded).to eq(7)   # 3 seeds + 4 reachable descendants
  end

  # The reason expansion exists. STXBP1 is annotated only to "Atypical spasm",
  # two levels below "Seizure" — a literal reading drops it, and no clinician
  # would accept a seizure panel without it.
  it "finds a gene annotated only to a distant descendant" do
    expect(build.panel.gene_symbols).to include("STXBP1")
    expect(build(expand: false).panel.gene_symbols).not_to include("STXBP1")
  end

  it "takes the seeds literally when expansion is off" do
    result = build(expand: false)

    expect(result.panel.gene_symbols).to match_array(%w[SCN1A ALDH7A1])
    expect(result.terms_expanded).to eq(3)
  end

  # 3,609 real HPO terms have more than one parent, stored as an array rather
  # than a string. Unrolling only the string form loses those edges and whole
  # branches vanish from the closure.
  it "follows every parent of a multi-parent term" do
    # KCNQ2 hangs off HP:0200134, which is a child of BOTH seeds. Reaching it
    # from Encephalopathy alone proves the second edge was walked.
    result = build(terms: [ "HP:0001298" ])

    expect(result.panel.gene_symbols).to include("KCNQ2")
  end

  it "does not reach across into an unrelated branch" do
    expect(build.panel.gene_symbols).not_to include("DYT1")
  end

  it "records why each gene is on the panel" do
    build
    scn1a = GenePanelMember.find_by(gene_symbol: "SCN1A")
    stxbp1 = GenePanelMember.find_by(gene_symbol: "STXBP1")

    expect(scn1a.evidence["direct"]).to be(true)
    expect(scn1a.evidence["annotation_count"]).to eq(2)
    expect(scn1a.evidence["hpo_terms"]).to match_array(%w[HP:0001250 HP:0011097])
    expect(scn1a.ncbi_gene_id).to eq("6323")

    expect(stxbp1.evidence["direct"]).to be(false)
  end

  it "rebuilds in place rather than accumulating members" do
    build
    annotate("NEWGENE", "HP:0001250")
    result = build

    expect(GenePanel.count).to eq(1)
    expect(result.panel.gene_count).to eq(5)
    expect(GenePanelMember.where(gene_symbol: "SCN1A").count).to eq(1)
  end

  it "builds from an explicit gene list" do
    result = described_class.from_genes(slug: "manual", name: "Manual",
                                        genes: [ "TTN", " MYH7 ", "TTN", "" ])

    expect(result.panel.gene_symbols).to match_array(%w[TTN MYH7])
    expect(result.panel.source).to eq(GenePanel::SOURCE_MANUAL)
  end

  describe "refusing to build something misleading" do
    it "names an HPO term that does not exist" do
      expect { build(terms: [ "HP:0001250", "HP:9999999" ]) }
        .to raise_error(ArgumentError, /HP:9999999/)
    end

    # A panel silently built from an empty knowledge base would be an empty
    # panel, and a filter on an empty panel matches nothing — indistinguishable
    # from "no candidates in these genes".
    it "refuses when the ontology is not loaded at all" do
      ReferenceTerm.delete_all
      expect { build }.to raise_error(described_class::MissingKnowledge, /load_knowledge/)
    end

    it "refuses when no gene is annotated to any of the terms" do
      ReferenceEvidenceRecord.delete_all
      expect { build }.to raise_error(described_class::MissingKnowledge, /no gene-phenotype/)
    end
  end
end
