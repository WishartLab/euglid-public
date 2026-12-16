require "rails_helper"

# ClinVar, gene evidence and the ACMG suggester are read only for candidates: the
# cascade reads none of their fields and the results page shows them only for
# surfaced variants. Running them over every allele is what the pipeline's own
# Phase 2 rule forbids, and on the reference trio it meant assessing 5,279,525
# alleles to display 2,312 — the ACMG stage alone spent 83 minutes on it.
RSpec.describe "enrichment scope", type: :service do
  let(:run) do
    job = Job.create!(job_type: :vcf_file, status: :running)
    r = AnalysisRun.create!(
      job: job, assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
      annotation_provider: AnalysisRun::PROVIDER_NATIVE, study_design: AnalysisRun::SINGLETON,
      available_fields: %w[gnomad_exome_all gene_symbol]
    )
    r.samples.create!(name: "P", ordinal: 0, pedigree_role: Sample::PROBAND)
    r
  end

  def plant(pos:, surfaced: false, comp_het: nil)
    hash = Allele.canonical_hash(assembly_accession: run.assembly_accession,
      chromosome_accession: "NC_000001.11", pos: pos, ref: "A", alt: "G")
    allele = Allele.create!(assembly_accession: run.assembly_accession,
      chromosome_accession: "NC_000001.11", chrom_label: "chr1", pos: pos, end_pos: pos,
      ref: "A", alt: "G", allele_hash: hash, variant_class: Allele::SNV)
    RunVariant.create!(analysis_run: run, allele: allele,
                       first_pass_ordinal: surfaced ? 1 : nil,
                       comp_het_group: comp_het,
                       comp_het_status: comp_het && RunVariant::COMP_HET_TRANS_CONFIRMED)
    AlleleAnnotation.create!(allele: allele, analysis_run: run,
      source_key: AlleleAnnotation::NATIVE_SOURCE, match_method: AlleleAnnotation::MATCH_INGEST,
      payload: { "gene_symbol" => "SCN1A" })
    allele
  end

  def seed_pass!
    fs = FilterSet.create!(name: "t", version: 1, definition: { "all" => [] })
    run.analysis_passes.create!(filter_set: fs, ordinal: 1, variant_count: 1, new_variant_count: 1)
  end

  def scoped_ids
    ids = []
    AcmgEvidenceRunAnnotator.new(run).send(:each_batch) { |recs| ids.concat(recs.map(&:allele_id)) }
    ids
  end

  it "assesses the cascade's survivors" do
    seed_pass!
    kept = plant(pos: 100, surfaced: true)
    plant(pos: 200)

    expect(scoped_ids).to eq([ kept.id ])
  end

  # If one half of a biallelic pair is a candidate and the other is not assessed,
  # the panel shows evidence for half a finding and hides the allele that makes
  # it recessive.
  it "includes a compound-het partner the cascade did not surface" do
    seed_pass!
    a = plant(pos: 100, surfaced: true, comp_het: "SCN1A")
    b = plant(pos: 200, surfaced: false, comp_het: "SCN1A")

    expect(scoped_ids).to match_array([ a.id, b.id ])
  end

  it "does not pull in a compound-het group with no candidate in it" do
    seed_pass!
    a = plant(pos: 100, surfaced: true)
    plant(pos: 300, comp_het: "TTN")
    plant(pos: 400, comp_het: "TTN")

    expect(scoped_ids).to eq([ a.id ])
  end

  # A null comp_het_group must not match another null. SQL says NULL = NULL is
  # unknown, but a hand-rolled IN list would have joined every unassessed variant
  # to every other one.
  it "does not treat two variants with no group as partners" do
    seed_pass!
    a = plant(pos: 100, surfaced: true)
    plant(pos: 200)
    plant(pos: 300)

    expect(scoped_ids).to eq([ a.id ])
  end

  # With no cascade evaluated, first_pass_ordinal is null everywhere and the scope
  # is empty — which is indistinguishable from "the cascade surfaced nothing".
  # Annotating zero alleles and reporting success is the exact failure this
  # pipeline is built to avoid.
  it "refuses to run before a cascade has been evaluated" do
    plant(pos: 100)

    expect { scoped_ids }.to raise_error(RunAnnotator::PreflightError, /run_passes/)
  end

  it "accepts an empty result once a cascade has actually run" do
    seed_pass!
    plant(pos: 100)

    expect(scoped_ids).to eq([])
  end

  it "assesses everything when SCOPE=all" do
    a = plant(pos: 100, surfaced: true)
    b = plant(pos: 200)

    # No cascade seeded: SCOPE=all must not raise either.
    allow(ENV).to receive(:[]).and_call_original
    allow(ENV).to receive(:[]).with("SCOPE").and_return("all")

    expect(scoped_ids).to match_array([ a.id, b.id ])
  end

  it "applies to gene evidence and ClinVar too, not just ACMG" do
    seed_pass!
    plant(pos: 100, surfaced: true)
    plant(pos: 200)

    expect(ClinvarRunAnnotator.new(run).send(:alleles_scope).count).to eq(1)
    expect(GeneEvidenceRunAnnotator.new(run).send(:enrichment_scope,
      AlleleAnnotation.where(analysis_run_id: run.id)
        .joins("JOIN run_variants ON run_variants.allele_id = allele_annotations.allele_id " \
               "AND run_variants.analysis_run_id = allele_annotations.analysis_run_id")).count).to eq(1)
  end

  # The assertion above tests the relation ClinVar *counts*. It was never the
  # relation ClinVar *annotated*: `processed` came from the scoped one while the
  # SQL join doing the work carried no enrichment restriction at all, so the stage
  # walked every allele in the run and reported "7 matched of 0" — a count of
  # candidates printed beside a count of the genome. Found on the first real CNV
  # run, one day after the scoping commit that was supposed to have fixed it.
  #
  # Scoping a relation nobody reads is worse than not scoping at all, because the
  # test passes. So this one asserts on rows written.
  describe "ClinVar annotates the shortlist, not everything it can join" do
    def clinvar_row_at(pos)
      ClinvarVariant.create!(
        chrom: "chr1", pos: pos, ref: "A", alt: "G", variation_id: pos,
        clinical_significance: "Pathogenic"
      )
    end

    def annotated_positions
      AlleleAnnotation.where(analysis_run_id: run.id)
                      .where("payload ->> 'clinvar_variation_id' IS NOT NULL")
                      .joins(:allele).order("alleles.pos").pluck("alleles.pos")
    end

    before do
      seed_pass!
      plant(pos: 100, surfaced: true)
      plant(pos: 200)
      clinvar_row_at(100)
      clinvar_row_at(200)
    end

    it "writes ClinVar fields onto the candidate and not onto the other allele" do
      ClinvarRunAnnotator.new(run).annotate!

      expect(annotated_positions).to eq([ 100 ])
    end

    it "reports a matched count that cannot exceed what it processed" do
      receipt = ClinvarRunAnnotator.new(run).annotate!

      expect(receipt["alleles_processed"]).to eq(1)
      expect(receipt["alleles_matched"]).to eq(1)
    end

    # X4. The receipt named the file and never the week; it now carries the
    # release clinvar:import recorded, as it stood when this stage ran.
    it "stamps the ClinVar release it read onto the receipt" do
      ReferenceDataRelease.record!(source: ClinvarRunAnnotator::RELEASE_SOURCE, version: "2026-08-04",
                                   record_count: 2, sha256: "a" * 64)

      receipt = ClinvarRunAnnotator.new(run).annotate!

      expect(receipt["release"]).to include("version" => "2026-08-04")
    end

    it "still annotates both under SCOPE=all" do
      allow(ENV).to receive(:[]).and_call_original
      allow(ENV).to receive(:[]).with("SCOPE").and_return("all")

      ClinvarRunAnnotator.new(run).annotate!

      expect(annotated_positions).to eq([ 100, 200 ])
    end
  end
end
