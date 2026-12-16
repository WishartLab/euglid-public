require "rails_helper"

RSpec.describe VariantAnnotationTools do
  let(:tools) { described_class.all.index_by(&:key) }

  def placement(**ranks)
    TaxonGroups.for(build(:genome, kingdom: nil, phylum: nil, class_name: nil, order_name: nil, family: nil,
                                   genus: nil, taxonomic_lineage: nil, organism_id: 1, **ranks))
  end

  let(:macaque) do
    placement(kingdom: "Metazoa", phylum: "Chordata", class_name: "Mammalia", order_name: "Primates", organism_id: 9544)
  end
  let(:arabidopsis) do
    placement(kingdom: "Viridiplantae", phylum: "Streptophyta", class_name: "Magnoliopsida", order_name: "Brassicales",
              family: "Brassicaceae", organism_id: 3702)
  end
  let(:rice) do
    placement(kingdom: "Viridiplantae", phylum: "Streptophyta", class_name: "Magnoliopsida", order_name: "Poales",
              organism_id: 39947)
  end

  def bundle(sources: [], known_variants: nil, protein_sequences: 100)
    VariantReferenceBundle.new(id: 44, assembly_accession: "GCF_000001735.4",
                               metadata: { "sources" => sources.map { |name| { "name" => name } },
                                           "known_variants" => known_variants,
                                           "validation" => { "protein_sequences" => protein_sequences } }.compact)
  end

  def write(tmp, yaml)
    path = Pathname(tmp).join("tools.yml")
    path.write(yaml)
    path
  end

  it "reads the registry the pipeline ships, with only the tools the bioservice runs marked in_pipeline" do
    expect(tools.keys).to include("normalization", "snpeff", "eva", "sift4g", "plantcaduceus", "gpn_brassicales")
    expect(tools.values.reject(&:planned?).map(&:key)).to contain_exactly("normalization", "snpeff", "eva")
    expect(tools.values.select(&:required).map(&:key)).to contain_exactly("normalization", "snpeff")
  end

  it "gives a macaque no plant tool, and says why" do
    %w[plantcaduceus gpn_brassicales aragwas].each do |key|
      verdict = described_class.verdict(tools.fetch(key), macaque, bundle)
      expect(verdict.state).to eq(:not_for_genome)
      expect(verdict.reason).to include("this genome is in Vertebrates (Chordata, Mammalia, Primates)")
    end
    expect(described_class.verdict(tools.fetch("plantcaduceus"), macaque, bundle).reason)
      .to start_with("PlantCaduceus is for Magnoliopsida")
    expect(described_class.verdict(tools.fetch("alliance"), macaque, bundle).state).to eq(:not_for_genome)
    expect(described_class.verdict(tools.fetch("snpeff"), macaque, bundle)).to be_applies
    expect(described_class.verdict(tools.fetch("sift4g"), macaque, bundle)).to be_applies
  end

  it "gives Arabidopsis the plant tools, and another flowering plant only the flowering-plant one" do
    %w[plantcaduceus gpn_brassicales aragwas].each do |key|
      expect(described_class.verdict(tools.fetch(key), arabidopsis, bundle)).to be_applies
    end
    expect(described_class.verdict(tools.fetch("plantcaduceus"), rice, bundle)).to be_applies
    expect(described_class.verdict(tools.fetch("gpn_brassicales"), rice, bundle).state).to eq(:not_for_genome)
    expect(described_class.verdict(tools.fetch("aragwas"), rice, bundle).state).to eq(:not_for_genome)
  end

  it "gives an unplaced genome only the tools meant for every genome" do
    unplaced = placement
    expect(described_class.verdict(tools.fetch("snpeff"), unplaced, nil)).to be_applies
    verdict = described_class.verdict(tools.fetch("plantcaduceus"), unplaced, nil)
    expect(verdict.state).to eq(:not_for_genome)
    expect(verdict.reason).to end_with("this genome is unplaced: Saccharomyces cerevisiae's NCBI lineage is not recorded")
  end

  it "takes EVA's answer from the bundle, and leaves it to the build without one" do
    eva = tools.fetch("eva")
    attached = described_class.verdict(eva, arabidopsis, bundle(sources: [ "eva" ], known_variants: "attached: EVA release 9, X, 5 variants"))
    expect(attached).to be_applies
    expect(attached.note).to eq("attached: EVA release 9, X, 5 variants")

    missing = described_class.verdict(eva, arabidopsis,
                                      bundle(known_variants: "not attached: EVA release 9 has no release for GCA_000001735.2"))
    expect(missing.state).to eq(:unavailable)
    expect(missing.reason).to eq("bundle 44: not attached: EVA release 9 has no release for GCA_000001735.2")

    unasked = described_class.verdict(eva, arabidopsis, bundle)
    expect(unasked.state).to eq(:unavailable)
    expect(unasked.reason).to include("built without asking for EVA").and include("ASSEMBLY=GCF_000001735.4 REBUILD=1 EVA=1")

    expect(described_class.verdict(eva, arabidopsis, nil).state).to eq(:at_build)
  end

  it "needs protein-coding transcripts for the protein tools" do
    sift = tools.fetch("sift4g")
    expect(described_class.verdict(sift, macaque, bundle(protein_sequences: 0)).state).to eq(:unavailable)
    expect(described_class.verdict(sift, macaque, nil).state).to eq(:at_build)
  end

  describe "a registry with a mistake in it" do
    def refused(tmp, spec)
      expect { described_class.all(write(tmp, { "tools" => { "thing" => spec } }.to_yaml)) }
    end

    let(:base) do
      { "name" => "Thing", "purpose" => "Does a thing", "status" => "planned", "required" => false, "applies_to" => "all" }
    end

    it "names the tool and the mistake" do
      Dir.mktmpdir do |tmp|
        refused(tmp, base.merge("applies_to" => { "groups" => [ "plants" ] }))
          .to raise_error(described_class::InvalidRegistry, /tool thing: unknown groups plants; known: vertebrates/)
        refused(tmp, base.merge("status" => "in_pipeline"))
          .to raise_error(described_class::InvalidRegistry, /is marked in_pipeline, but the bioservice runs only/)
        refused(tmp, base.merge("required" => true))
          .to raise_error(described_class::InvalidRegistry, /a planned tool cannot be required/)
        refused(tmp, base.merge("needs" => [ "gpu" ]))
          .to raise_error(described_class::InvalidRegistry, /unknown needs gpu/)
        refused(tmp, base.merge("applies_to" => { "taxon_ids" => [ "3702" ] }))
          .to raise_error(described_class::InvalidRegistry, /taxon_ids must be integers/)
        refused(tmp, base.merge("applies_to" => { "taxa" => [] }))
          .to raise_error(described_class::InvalidRegistry, /applies_to.taxa must be a non-empty list/)
        refused(tmp, base.merge("applies_to" => { "kingdom" => [ "Fungi" ] }))
          .to raise_error(described_class::InvalidRegistry, /applies_to has unknown keys kingdom/)
        refused(tmp, base.merge("colour" => "red"))
          .to raise_error(described_class::InvalidRegistry, /unknown keys colour/)
        refused(tmp, base.except("purpose"))
          .to raise_error(described_class::InvalidRegistry, /needs a purpose/)
        expect { described_class.all(write(tmp, "tools: {}\n")) }
          .to raise_error(described_class::InvalidRegistry, /has no tools/)
      end
    end
  end
end
