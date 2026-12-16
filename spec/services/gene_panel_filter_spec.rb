require "rails_helper"

# `gene_panel` is the one filter field that is neither a column nor a payload key:
# it is a set-membership test against gene_panel_members, joined on the gene_symbol
# the annotation carries.
#
# Its availability has two halves, and both matter. The run has to carry
# gene_symbol, and the named panel has to exist. A cascade referencing a panel
# nobody built must report that by name — an empty panel compiles to a predicate
# that matches nothing, which reads identically to "no candidates in these genes"
# and is the exact failure mode the whole availability contract exists to prevent.
RSpec.describe "gene_panel filtering", type: :service do
  let(:run) do
    job = Job.create!(job_type: :vcf_file, status: :running)
    AnalysisRun.create!(
      job: job, assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
      annotation_provider: AnalysisRun::PROVIDER_NATIVE, study_design: AnalysisRun::SINGLETON,
      available_fields: %w[filter_status gene_symbol gnomad_exome_all]
    )
  end

  def plant(pos:, gene:, af: nil)
    hash = Allele.canonical_hash(assembly_accession: run.assembly_accession,
      chromosome_accession: "NC_000001.11", pos: pos, ref: "A", alt: "G")
    allele = Allele.create!(assembly_accession: run.assembly_accession,
      chromosome_accession: "NC_000001.11", chrom_label: "chr1", pos: pos, end_pos: pos,
      ref: "A", alt: "G", allele_hash: hash, variant_class: Allele::SNV)
    RunVariant.create!(analysis_run: run, allele: allele, filter_status: "PASS")
    payload = { "gene_symbol" => gene }
    payload["gnomad_exome_all"] = af unless af.nil?
    AlleleAnnotation.create!(allele: allele, analysis_run: run,
      source_key: AlleleAnnotation::NATIVE_SOURCE,
      match_method: AlleleAnnotation::MATCH_INGEST, payload: payload)
    allele
  end

  def positions(defn)
    result = described_class_evaluator(defn)
    RunVariant.where(id: result.matched_ids).joins(:allele).order("alleles.pos").pluck("alleles.pos")
  end

  def described_class_evaluator(defn) = FilterSetEvaluator.new(run, defn).evaluate

  let!(:epilepsy) do
    GenePanelBuilder.from_genes(slug: "epilepsy", name: "Epilepsy",
                                genes: %w[SCN1A KCNQ2 STXBP1]).panel
  end
  let!(:cardiac) do
    GenePanelBuilder.from_genes(slug: "cardiac", name: "Cardiac", genes: %w[MYH7 TTN]).panel
  end

  before do
    plant(pos: 100, gene: "SCN1A")
    plant(pos: 200, gene: "MYH7")
    plant(pos: 300, gene: "BRCA1")     # on no panel
    plant(pos: 400, gene: "KCNQ2")
  end

  it "keeps only variants in the named panel's genes" do
    expect(positions({ "field" => "gene_panel", "op" => "eq", "value" => "epilepsy" }))
      .to eq([ 100, 400 ])
  end

  it "unions across several panels" do
    expect(positions({ "field" => "gene_panel", "op" => "in", "value" => %w[epilepsy cardiac] }))
      .to eq([ 100, 200, 400 ])
  end

  it "excludes a panel's genes with ne" do
    expect(positions({ "field" => "gene_panel", "op" => "ne", "value" => "epilepsy" }))
      .to eq([ 200, 300 ])
  end

  it "composes with the ordinary field predicates" do
    plant(pos: 500, gene: "STXBP1", af: 0.4)
    defn = { "all" => [
      { "field" => "gene_panel", "op" => "eq", "value" => "epilepsy" },
      { "field" => "gnomad_exome_all", "op" => "lt_or_null", "value" => 0.001 }
    ] }

    # 100 and 400 have no frequency at all, which lt_or_null keeps; 500 is common.
    expect(positions(defn)).to eq([ 100, 400 ])
  end

  # ANNOVAR emits a ';'-joined symbol where a variant spans two gene models. On the
  # reference trio that is 11 rows in 200,000 — rare, but a variant whose *second*
  # gene is the panel gene would be dropped by a raw string comparison.
  it "matches when the annotation names two genes" do
    plant(pos: 600, gene: "COLCA1;KCNQ2")

    expect(positions({ "field" => "gene_panel", "op" => "eq", "value" => "epilepsy" }))
      .to eq([ 100, 400, 600 ])
  end

  describe "availability" do
    it "reports a panel that does not exist rather than matching nothing" do
      result = described_class_evaluator(
        { "field" => "gene_panel", "op" => "eq", "value" => "no_such_panel" }
      )

      expect(result).not_to be_evaluable
      expect(result.unavailable).to include("gene_panel:no_such_panel")
      expect(result.matched_ids).to be_nil
    end

    it "names only the missing panel when some of several exist" do
      result = described_class_evaluator(
        { "field" => "gene_panel", "op" => "in", "value" => %w[epilepsy ghost] }
      )

      expect(result.unavailable).to contain_exactly("gene_panel:ghost")
    end

    # A run whose annotator never produced gene_symbol cannot answer the question
    # at all, however well-built the panel is.
    it "reports gene_symbol missing when the run does not carry it" do
      run.update!(available_fields: %w[filter_status])
      result = described_class_evaluator(
        { "field" => "gene_panel", "op" => "eq", "value" => "epilepsy" }
      )

      expect(result.unavailable).to include("field:gene_symbol")
    end

    it "rejects an operator that has no meaning for a set membership test" do
      expect {
        described_class_evaluator({ "field" => "gene_panel", "op" => "gte", "value" => "epilepsy" })
      }.to raise_error(FilterSetEvaluator::DefinitionError, /gene_panel supports/)
    end
  end

  # A CNV has no `gene_symbol`: the consequence engine skips symbolic ALTs, so the
  # genes under a copy-number call arrive from an interval overlap under their own
  # key. A panel that read only `gene_symbol` would exclude every CNV silently,
  # which looks exactly like "no CNV hit the panel".
  describe "a copy-number call, whose genes come from an overlap" do
    def plant_cnv(pos:, genes:)
      hash = Allele.canonical_hash(assembly_accession: run.assembly_accession,
        chromosome_accession: "NC_000001.11", pos: pos, ref: "N", alt: "<DEL>")
      allele = Allele.create!(assembly_accession: run.assembly_accession,
        chromosome_accession: "NC_000001.11", chrom_label: "chr1", pos: pos,
        end_pos: pos + 99_999, ref: "N", alt: "<DEL>",
        allele_hash: hash, variant_class: Allele::DEL)
      RunVariant.create!(analysis_run: run, allele: allele, filter_status: "PASS")
      AlleleAnnotation.create!(allele: allele, analysis_run: run,
        source_key: AlleleAnnotation::NATIVE_SOURCE,
        match_method: AlleleAnnotation::MATCH_RECIPROCAL_OVERLAP,
        payload: { "cnv_kind" => "loss", "cnv_gene_symbols" => genes.join(";") })
      allele
    end

    before { run.update!(available_fields: run.available_fields + [ "cnv_gene_symbols" ]) }

    it "is on the panel when any gene it covers is" do
      plant_cnv(pos: 900_001, genes: %w[FOO KCNQ2 BAR])

      expect(positions({ "field" => "gene_panel", "op" => "eq", "value" => "epilepsy" }))
        .to include(900_001)
    end

    it "reads an inversion's genes from AnnotSV, under their own key" do
      allele = plant_cnv(pos: 900_001, genes: [])
      AlleleAnnotation.where(allele: allele).update_all(payload: { "annotsv_sv_type" => "INV", "sv_gene_symbols" => "FOO;KCNQ2" })

      expect(positions({ "field" => "gene_panel", "op" => "eq", "value" => "epilepsy" }))
        .to include(900_001)
    end

    it "is not on the panel when none of them is" do
      plant_cnv(pos: 900_001, genes: %w[FOO BAR])

      expect(positions({ "field" => "gene_panel", "op" => "eq", "value" => "epilepsy" }))
        .not_to include(900_001)
    end

    # concat_ws skips nulls rather than leaving a stray separator, so an SNV that
    # carries only gene_symbol still resolves against the same expression.
    it "does not stop an ordinary SNV resolving against the same panel" do
      plant_cnv(pos: 900_001, genes: %w[FOO BAR])

      expect(positions({ "field" => "gene_panel", "op" => "eq", "value" => "epilepsy" }))
        .to include(100)
    end

    # Availability has to be satisfied by either key. Requiring gene_symbol would
    # report NOT EVALUATED on a run that carries only the CNV genes and can
    # genuinely resolve the panel.
    it "resolves the panel on a run that carries no gene_symbol at all" do
      run.update!(available_fields: run.available_fields - [ "gene_symbol" ])
      cnv = plant_cnv(pos: 900_001, genes: %w[SCN1A])

      result = described_class_evaluator(
        { "field" => "gene_panel", "op" => "eq", "value" => "epilepsy" }
      )

      expect(result).to be_evaluable
      expect(RunVariant.where(id: result.matched_ids).pluck(:allele_id)).to include(cnv.id)
    end
  end
end
