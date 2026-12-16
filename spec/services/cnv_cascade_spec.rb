require "rails_helper"

# The first cascade in this pipeline that filters on the structural catalogs.
#
# Every field it names comes from one source, so the whole thing has one failure
# mode worth guarding: a run annotated without the CNV catalogs must report NOT
# EVALUATED rather than a count. "No CNV candidates" and "we never looked at the
# CNV catalogs" are different answers and must not read the same.
#
# The passes are otherwise geometry made into predicates, so what these test is
# the polarity — that benign evidence excludes, pathogenic evidence includes, and
# neither one does the other's job.
RSpec.describe FilterTemplates::CnvCascade do
  CNV_FIELDS = %w[
    cnv_kind cnv_length cnv_population_frequency cnv_benign_gold_standard
    cnv_coding_exon_overlap cnv_gene_count cnv_gene_symbols
    cnv_clinvar_significance cnv_clingen_haploinsufficiency
    cnv_clingen_triplosensitivity cnv_clingen_recurrent_regions
  ].freeze

  let(:run) do
    job = Job.create!(job_type: :vcf_file, status: :running)
    AnalysisRun.create!(
      job: job, assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
      annotation_provider: AnalysisRun::PROVIDER_NATIVE, study_design: AnalysisRun::SINGLETON,
      available_fields: CNV_FIELDS + %w[zygosity]
    ).tap { |r| r.samples.create!(name: "P", ordinal: 0, pedigree_role: Sample::PROBAND) }
  end

  # One copy-number call, the proband's genotype for it, and the payload the
  # structural source would have written. `payload: nil` plants an allele with no
  # annotation at all — an SNV, or a call too small for the catalogs to resolve.
  # `zygosity: nil` is a caller that wrote no genotype.
  def plant(pos:, payload: {}, variant_class: Allele::DEL, span: 100_000, zygosity: VariantCall::HET)
    hash = Allele.canonical_hash(assembly_accession: run.assembly_accession,
      chromosome_accession: "NC_000001.11", pos: pos, ref: "N", alt: "<DEL>")
    allele = Allele.create!(assembly_accession: run.assembly_accession,
      chromosome_accession: "NC_000001.11", chrom_label: "chr1", pos: pos,
      end_pos: pos + span - 1, ref: "N", alt: "<DEL>",
      allele_hash: hash, variant_class: variant_class)
    RunVariant.create!(analysis_run: run, allele: allele, filter_status: "PASS")
    VariantCall.create!(analysis_run: run, sample: run.samples.first, allele: allele, zygosity: zygosity)
    unless payload.nil?
      AlleleAnnotation.create!(allele: allele, analysis_run: run,
        source_key: AlleleAnnotation::NATIVE_SOURCE,
        match_method: AlleleAnnotation::MATCH_RECIPROCAL_OVERLAP,
        payload: { "cnv_kind" => "loss", "cnv_length" => span }.merge(payload))
    end
    allele
  end

  def pass(label) = described_class.passes.find { |p| p[:label] == label }.fetch(:definition)

  def positions(label)
    result = FilterSetEvaluator.new(run, pass(label)).evaluate
    RunVariant.where(id: result.matched_ids).joins(:allele).order("alleles.pos")
              .pluck("alleles.pos")
  end

  # --- the pass that must exist for any of this to be worth running ------------

  describe "when the run was never annotated against the CNV catalogs" do
    let(:run) do
      job = Job.create!(job_type: :vcf_file, status: :running)
      AnalysisRun.create!(
        job: job, assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
        annotation_provider: AnalysisRun::PROVIDER_NATIVE,
        study_design: AnalysisRun::SINGLETON,
        available_fields: %w[gnomad_exome_all gene_symbol zygosity]
      ).tap { |r| r.samples.create!(name: "P", ordinal: 0, pedigree_role: Sample::PROBAND) }
    end

    it "reports every pass unevaluable rather than a count of zero" do
      plant(pos: 1_000_001, payload: { "cnv_population_frequency" => 0.0001 })

      described_class.passes.each do |p|
        result = FilterSetEvaluator.new(run, p[:definition]).evaluate

        expect(result).not_to be_evaluable, "#{p[:label]} silently evaluated"
        expect(result.count).to be_nil
        expect(result.unavailable).to include("field:cnv_kind")
      end
    end
  end

  it "evaluates to a real count once the catalogs have run, even with no candidates" do
    plant(pos: 1_000_001, payload: { "cnv_population_frequency" => 0.5 })

    result = FilterSetEvaluator.new(run, pass("Rare, gene-affecting")).evaluate

    expect(result).to be_evaluable
    expect(result.count).to eq(0)
  end

  # --- selecting copy-number calls ---------------------------------------------

  describe "cnv_kind present as the way a pass selects CNVs" do
    # Only a dosage class large enough for the reference catalogs to resolve gets
    # any cnv_* payload, so its presence is exactly "is this a CNV worth asking
    # the catalogs about".
    it "ignores an SNV in the same run" do
      plant(pos: 1_000_001, payload: { "cnv_population_frequency" => 0.0001,
                                       "cnv_coding_exon_overlap" => true })
      plant(pos: 2_000_001, variant_class: Allele::SNV, span: 1,
            payload: nil)

      expect(positions("Rare, gene-affecting")).to eq([ 1_000_001 ])
    end
  end

  # --- pass 1: rare and gene-affecting -----------------------------------------

  describe "Rare, gene-affecting" do
    it "keeps a rare exon-removing deletion" do
      plant(pos: 1_000_001, payload: { "cnv_population_frequency" => 0.0001,
                                       "cnv_coding_exon_overlap" => true })

      expect(positions("Rare, gene-affecting")).to eq([ 1_000_001 ])
    end

    it "keeps one absent from every healthy cohort" do
      # A novel CNV has no frequency at all. lt_or_null is what keeps it: plain
      # `lt` drops the NULL and discards exactly the variants this pass is for.
      plant(pos: 1_000_001, payload: { "cnv_coding_exon_overlap" => true })

      expect(positions("Rare, gene-affecting")).to eq([ 1_000_001 ])
    end

    it "drops one common in a healthy cohort" do
      plant(pos: 1_000_001, payload: { "cnv_population_frequency" => 0.15,
                                       "cnv_coding_exon_overlap" => true })

      expect(positions("Rare, gene-affecting")).to be_empty
    end

    it "drops a DGV gold-standard match however rare the rollup says it is" do
      # A curated merge across studies is a stronger benign statement than the
      # rollup can express, so it excludes on its own.
      plant(pos: 1_000_001, payload: { "cnv_population_frequency" => 0.0001,
                                       "cnv_benign_gold_standard" => true,
                                       "cnv_coding_exon_overlap" => true })

      expect(positions("Rare, gene-affecting")).to be_empty
    end

    it "drops an intronic deletion that removes no coding sequence" do
      plant(pos: 1_000_001, payload: { "cnv_population_frequency" => 0.0001,
                                       "cnv_coding_exon_overlap" => false })

      expect(positions("Rare, gene-affecting")).to be_empty
    end

    # jsonb ->> renders a JSON boolean as the text "true"/"false". A definition
    # carrying a bare Ruby true would be quoted by the adapter and only look
    # correct, so the template spells the string out and this pins that it works.
    it "reads the boolean payload key as the text postgres renders it" do
      plant(pos: 1_000_001, payload: { "cnv_population_frequency" => 0.0001,
                                       "cnv_coding_exon_overlap" => true })
      plant(pos: 2_000_001, payload: { "cnv_population_frequency" => 0.0001,
                                       "cnv_coding_exon_overlap" => false })

      expect(positions("Rare, gene-affecting")).to eq([ 1_000_001 ])
    end
  end

  # --- pass 2: known dosage-sensitive ------------------------------------------

  describe "Known dosage-sensitive" do
    it "keeps a match to a pathogenic ClinVar structural variant" do
      plant(pos: 1_000_001, payload: { "cnv_clinvar_significance" => "Pathogenic" })

      expect(positions("Known dosage-sensitive")).to eq([ 1_000_001 ])
    end

    it "does not treat conflicting classifications as pathogenic" do
      # "Conflicting classifications of pathogenicity" contains the word and is
      # not the finding. Matched exactly rather than by substring for this reason.
      plant(pos: 1_000_001,
            payload: { "cnv_clinvar_significance" =>
                        "Conflicting classifications of pathogenicity" })
      plant(pos: 2_000_001, payload: { "cnv_clinvar_significance" => "Benign" })

      expect(positions("Known dosage-sensitive")).to be_empty
    end

    it "keeps a deletion of a haploinsufficient region" do
      plant(pos: 1_000_001,
            payload: { "cnv_kind" => "loss", "cnv_coding_exon_overlap" => true,
                       "cnv_clingen_haploinsufficiency" =>
                         "Sufficient Evidence for Haploinsufficiency" })

      expect(positions("Known dosage-sensitive")).to eq([ 1_000_001 ])
    end

    # ClinGen 2E: both breakpoints in one gene is a sequence variant, and an
    # intronic deletion removes no dose of anything. Read as region overlap, 399 of
    # GIAB's Han trio's deletions were known dosage-sensitive (29 October).
    it "does not count a deletion inside a haploinsufficient gene that removes no coding sequence" do
      plant(pos: 1_000_001, span: 300,
            payload: { "cnv_kind" => "loss", "cnv_coding_exon_overlap" => false,
                       "cnv_clingen_haploinsufficiency" =>
                         "Sufficient Evidence for Haploinsufficiency" })
      plant(pos: 2_000_001, span: 300,
            payload: { "cnv_coding_exon_overlap" => false,
                       "cnv_clingen_recurrent_regions" => [ "15q11.2 recurrent region" ] })

      expect(positions("Known dosage-sensitive")).to be_empty
    end

    # The polarity that inverts a conclusion. Dosage evidence is direction
    # specific: duplicating a haploinsufficient gene is not the finding
    # haploinsufficiency describes, and scoring it as one is a false positive on
    # the strongest signal in the system.
    it "does not keep a duplication of that same region on the haploinsufficiency rating" do
      plant(pos: 1_000_001,
            payload: { "cnv_kind" => "gain",
                       "cnv_clingen_haploinsufficiency" =>
                         "Sufficient Evidence for Haploinsufficiency",
                       "cnv_clingen_triplosensitivity" => "No Evidence for Triplosensitivity" })

      expect(positions("Known dosage-sensitive")).to be_empty
    end

    it "keeps that duplication once the region is triplosensitive" do
      plant(pos: 1_000_001,
            payload: { "cnv_kind" => "gain", "cnv_coding_exon_overlap" => true,
                       "cnv_clingen_triplosensitivity" =>
                         "Sufficient Evidence for Triplosensitivity" })

      expect(positions("Known dosage-sensitive")).to eq([ 1_000_001 ])
    end

    it "reads an unspecified <CNV> as evidence in either direction" do
      plant(pos: 1_000_001,
            payload: { "cnv_kind" => "both", "cnv_coding_exon_overlap" => true,
                       "cnv_clingen_haploinsufficiency" =>
                         "Sufficient Evidence for Haploinsufficiency" })

      expect(positions("Known dosage-sensitive")).to eq([ 1_000_001 ])
    end

    it "does not fire on a region rated as having no dosage evidence" do
      plant(pos: 1_000_001,
            payload: { "cnv_kind" => "loss",
                       "cnv_clingen_haploinsufficiency" =>
                         "No Evidence for Haploinsufficiency" })

      expect(positions("Known dosage-sensitive")).to be_empty
    end

    # Several recurrent regions -- 15q11.2, 16p13.11 -- are common enough in
    # population cohorts that a rarity threshold correct for everything else
    # would filter them out. This pass deliberately has none.
    it "keeps a recurrent region hit that a rarity threshold would have dropped" do
      plant(pos: 1_000_001,
            payload: { "cnv_population_frequency" => 0.02, "cnv_coding_exon_overlap" => true,
                       "cnv_clingen_recurrent_regions" => [ "15q11.2 recurrent region" ] })

      expect(positions("Known dosage-sensitive")).to eq([ 1_000_001 ])
      expect(positions("Rare, gene-affecting")).to be_empty
    end
  end

  # --- pass 3: large or gene-rich ----------------------------------------------

  describe "Large or gene-rich" do
    it "keeps a rare CNV over 1 Mb with nothing else known about it" do
      plant(pos: 1_000_001, span: 2_000_000, payload: { "cnv_length" => 2_000_000 })

      expect(positions("Large or gene-rich")).to eq([ 1_000_001 ])
    end

    it "keeps a rare CNV covering ClinGen section 3's first band of genes" do
      plant(pos: 1_000_001, payload: { "cnv_gene_count" => 25 })

      expect(positions("Large or gene-rich")).to eq([ 1_000_001 ])
    end

    it "drops one just under both thresholds" do
      plant(pos: 1_000_001, payload: { "cnv_length" => 999_999, "cnv_gene_count" => 24 })

      expect(positions("Large or gene-rich")).to be_empty
    end

    it "still applies the rarity cut" do
      plant(pos: 1_000_001,
            payload: { "cnv_length" => 2_000_000, "cnv_population_frequency" => 0.15 })

      expect(positions("Large or gene-rich")).to be_empty
    end
  end

  # --- whose call it is ----------------------------------------------------------

  # GIAB's Han trio (29 October): 90 of the 414 calls this cascade surfaced were
  # the parents' alone. A copy-number caller often writes no genotype or a partial
  # one, so only a call of the proband as reference is dropped.
  describe "the proband's genotype" do
    it "drops a call the proband is reference for, and keeps one with no genotype" do
      rare = { "cnv_population_frequency" => 0.0001, "cnv_coding_exon_overlap" => true }
      plant(pos: 1_000_001, payload: rare)
      plant(pos: 2_000_001, payload: rare, zygosity: VariantCall::HOM_REF)
      plant(pos: 3_000_001, payload: rare, zygosity: VariantCall::MISSING)
      plant(pos: 4_000_001, payload: rare, zygosity: nil)

      expect(positions("Rare, gene-affecting")).to eq([ 1_000_001, 3_000_001, 4_000_001 ])
    end

    it "applies to every pass" do
      described_class.passes.each do |p|
        expect(p[:definition].to_json).to include('"sample":"proband"'), "#{p[:label]} reads no genotype"
        expect(p[:version]).to eq(2)
      end
    end
  end

  # --- the template contract ----------------------------------------------------

  it "seeds three filter sets and returns them in cascade order" do
    seeded = described_class.upsert!

    expect(seeded.map { |s| s[:label] })
      .to eq([ "Rare, gene-affecting", "Known dosage-sensitive", "Large or gene-rich" ])
    expect(seeded.map { |s| s[:filter_set].name })
      .to eq(%w[euglid_cnv_rare_genic euglid_cnv_known_dosage euglid_cnv_large_or_gene_rich])
  end

  it "is reachable by name alongside the SNV cascades" do
    expect(FilterTemplates.fetch("cnv")).to eq(described_class)
    expect(FilterTemplates.names).to include("cnv")
  end

  # Every field named in a definition has to be one the structural source
  # actually declares, or the pass reports NOT EVALUATED on a correctly annotated
  # run and no amount of reading the payload explains why.
  it "names only fields the structural source publishes" do
    named = described_class.passes.flat_map { |p| field_names(p[:definition]) }.uniq

    # The proband's genotype is the one field not from the catalogs.
    expect(named - CNV_FIELDS - FilterSetEvaluator::VARIANT_CALL_COLUMNS).to be_empty
  end

  def field_names(node)
    return [ node["field"] ] if node.key?("field")

    (node["all"] || node["any"] || [ node["not"] ]).compact.flat_map { |n| field_names(n) }
  end
end
