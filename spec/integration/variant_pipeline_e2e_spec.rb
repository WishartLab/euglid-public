require "rails_helper"
require Rails.root.join("spec/support/reference_knowledge_fixture")

# The whole canonical path in one example: a submitted trio VCF becomes three
# integer pass counts.
#
# Every other spec covers one link. This one exists because the links were
# individually correct and the chain still returned nothing — three separate times.
# Annotations were written under a source_key the cascade does not join on; the
# fields were never published to analysis_runs.available_fields; the ClinVar join
# used the wrong contig convention. Each reported success. Each left every pass
# reporting NOT EVALUATED, or matching zero, over data that was sitting in the
# table. A per-unit test cannot see any of that.
#
# The annotation service is replayed from spec/fixtures/annotation_seam/, a real
# request/response pair captured from the live dev service against real catalogs.
# So the frequencies, consequences and predictors here are gnomAD's, ANNOVAR's and
# dbNSFP's actual answers — not invented ones — while the test itself needs no
# catalogs, no ANNOVAR licence and no network. bioservice/tests/fixtures holds the
# same two files byte for byte, which is what makes drift between the two sides of
# the seam a test failure rather than a production surprise.
RSpec.describe "canonical variant pipeline", :aggregate_failures do
  SEAM = Rails.root.join("spec/fixtures/annotation_seam")

  let(:request_fixture)  { JSON.parse(SEAM.join("annotate_request.json").read) }
  let(:response_fixture) { JSON.parse(SEAM.join("annotate_response.json").read) }

  # key -> annotations, re-indexed by locus. The recorded keys are 1..19; a real
  # run sends allele ids, so the replay matches on coordinates and echoes back
  # whatever key the caller used.
  let(:by_locus) do
    loci = request_fixture["loci"].index_by { |l| l["key"] }
    response_fixture["results"].to_h do |r|
      l = loci.fetch(r["key"])
      [ [ l["chrom"], l["pos"], l["ref"], l["alt"] ], r["annotations"] ]
    end
  end

  let(:health) do
    { "sources" => response_fixture["sources"].map { |n, s|
        { "name" => n, "available" => s["status"] == "ok", "detail" => s["catalog"].to_s } },
      "usable" => response_fixture["sources"].select { |_, s| s["status"] == "ok" }.keys }
  end

  before do
    # Normalization runs bcftools in the bioservice. Its answer for this fixture,
    # with no reference (split only), is checked in beside it: the one
    # multi-allelic site split into two rows that carry OLD_REC.
    stub_vcf_normalization(
      output: Rails.root.join("spec/fixtures/variants/giab_trio_designed.normalized.vcf")
    )
    allow(PythonAnnotationClient).to receive(:health).and_return(health)
    allow(PythonAnnotationClient).to receive(:annotate) do |loci:, **|
      matched = loci.filter_map do |l|
        payload = by_locus[[ l[:chrom], l[:pos], l[:ref], l[:alt] ]]
        { "key" => l[:key], "annotations" => payload } if payload
      end
      { "results" => matched, "sources" => response_fixture["sources"] }
    end
  end

  let(:job) do
    Job.create!(
      job_type: :vcf_file, status: :queued,
      genome_file_path: Rails.root.join("spec/fixtures/variants/giab_trio_designed.vcf").to_s,
      pedigree_roles: { "HG005" => "proband", "HG007" => "mother", "HG006" => "father" }
    )
  end

  let(:run) { AnalysisRun.find_by(job_id: job.id) }

  # Loaded before the job runs, because gene evidence refuses to run without it
  # and ACMG's PVS1 reads the dosage curation it produces.
  before do
    ReferenceKnowledgeFixture.load!
    VariantIngestJob.new.perform(job.job_id)
  end

  it "completes the job and ingests every allele" do
    expect(job.reload.status).to eq("completed")
    expect(job.error_message).to be_nil

    # 18 VCF rows, one of them multi-allelic, so 19 alleles.
    expect(run.records_loaded).to eq(20)
    expect(run.study_design).to eq("trio")
  end

  it "keeps the declared pedigree rather than guessing from sample names" do
    # GIAB names carry none of the _C_/_M_/_F_ hints the inference path relies on,
    # so without declared roles this run is an unrelated cohort with no proband —
    # and every pass carrying a `sample: "proband"` predicate goes unevaluated.
    expect(run.samples.pluck(:name, :pedigree_role)).to match_array(
      [ [ "HG005", "proband" ], [ "HG007", "mother" ], [ "HG006", "father" ] ]
    )
  end

  it "publishes the annotated fields onto the run" do
    # available_fields is a varchar[] the ingest writes once. A field missing here
    # is reported NOT EVALUATED no matter how many annotation rows exist.
    expect(run.available_fields).to include(
      "gnomad_exome_all", "gnomad_genome_all", "typeseq", "effect",
      "revel_score", "cadd_phred"
    )
  end

  it "writes annotations under the key the cascade actually joins on" do
    keys = AlleleAnnotation.where(analysis_run_id: run.id).distinct.pluck(:source_key)
    expect(keys).to include(AlleleAnnotation::NATIVE_SOURCE)
  end

  it "returns a count for every pass, with nothing unavailable" do
    passes = run.analysis_passes.order(:ordinal)

    # The gate this whole pipeline exists for. Before the catalogs were wired these
    # were nil, naming six fields the run could not answer for.
    expect(passes.map(&:unavailable_fields)).to all(be_empty)
    expect(passes.map(&:label)).to eq([ "Strict", "Relaxed", "Splice / synonymous" ])
    # 4/7/2, not 3/6/1. These counts rose by one variant in every pass when the
    # seam fixture was re-recorded, and the extra variant is the point of F3.
    #
    # ANNOVAR's splicing window was raised from its 2 bp default to 15 bp with
    # `exonic_splicing`, and the fixture predated it. Re-recording moved three
    # loci: one from `intronic` to `splicing`, two from `exonic` to
    # `exonic;splicing`. The cascade admits `typeseq in [exonic, splicing]`, so
    # the reclassified intronic variant is now surfaced — correctly, at the
    # setting this pipeline actually runs at.
    #
    # Which means these expectations had been asserting the *old* window's answers
    # for as long as the fixture was stale. A setting that changes what a
    # consequence means is exactly the kind of change an end-to-end test exists to
    # catch, and this one could not.
    expect(passes.map(&:variant_count)).to eq([ 4, 7, 2 ])

    # Each pass counts only what earlier passes did not already surface. Pass 3
    # earning its own variants is deliberate: chr10:35605632 is a rare splice
    # variant at proband depth 7, under pass 1's >=10 and pass 2's >=8, and pass 3
    # has no depth predicate. It is the kind of variant only the splice pass can
    # reach, which is the whole reason that pass exists.
    expect(passes.map(&:new_variant_count)).to eq([ 4, 3, 1 ])
    expect(run.run_variants.where.not(first_pass_ordinal: nil).count).to eq(8)
  end

  it "derives the inheritance the declared pedigree implies" do
    tally = run.run_variants.group(:inheritance).count

    # Three variants have both parents at a confident 0/0 (depth 30, GQ 60), which
    # is the only shape that earns `de_novo`. A fourth has the same proband
    # genotype but the mother at depth 5 / GQ 9 — indistinguishable from a no-call,
    # so it degrades rather than being claimed. That degradation is the largest
    # false-positive control in trio analysis; if these two ever swap, the guard
    # has regressed and this line is the alarm.
    expect(tally["de_novo"]).to eq(3)
    expect(tally["de_novo_unconfirmed"]).to eq(1)

    expect(tally).to eq({
      "de_novo" => 3, "de_novo_unconfirmed" => 1, "maternal" => 5,
      "paternal" => 3, "inherited" => 5, "hom_recessive" => 3
    })
    expect(tally.values.sum).to eq(20)
  end

  it "applies proband-scoped QC, not site-wide QC" do
    # chr3:38002542 is a rare exonic variant that clears every frequency and
    # consequence predicate in the relaxed pass, and is excluded solely because the
    # proband was called at depth 6 against a threshold of 8. Both parents are at
    # depth 30, so a predicate that looked at the site rather than at the proband
    # would let it through — and `sample: "proband"` is the reason declared
    # pedigree roles had to exist at all.
    shallow = allele_at("chr3", 38002542, "C", "T")
    expect(shallow).to be_present
    expect(run.run_variants.find_by(allele_id: shallow.id).first_pass_ordinal).to be_nil
  end

  it "gives each ALT of a multi-allelic site its own frequency" do
    # chr2:20667362 carries two insertions whose gnomAD frequencies differ by 4x.
    # Reading element zero of the per-ALT array would report the first ALT's
    # frequency for both — a common allele's frequency attached to a rarer one,
    # which is precisely backwards for a rarity filter.
    short = allele_at("chr2", 20667362, "G", "GGGCGGCGGC")
    long  = allele_at("chr2", 20667362, "G", "GGGCGGCGGCGGCGGCGGC")

    expect(payload_for(short)["gnomad_exome_all"]).to be_within(1e-6).of(0.69882)
    expect(payload_for(long)["gnomad_exome_all"]).to be_within(1e-6).of(0.159429)
  end

  it "joins gene-level knowledge onto the alleles that land in curated genes" do
    # ATP13A2 — Kufor-Rakeb syndrome. A missense here should carry the disease
    # links, the HPO terms, and the constraint scores an analyst would look up by
    # hand as steps 2 through 5 of the manual workflow.
    payload = payload_for(allele_at("chr1", 16_991_787, "G", "A"))

    expect(payload["gene_symbol"]).to eq("ATP13A2")
    expect(payload.dig("gene_evidence", "clingen_validity", "classifications")).to be_present
    expect(payload["hpo_terms"]).to be_present
    expect(payload["disease_ids"]).to be_present
    expect(payload["gnomad_constraint_loeuf"]).to be_a(Float)
  end

  it "takes constraint from the MANE Select transcript when the gene has several" do
    payload = payload_for(allele_at("chr1", 16_991_787, "G", "A"))
    mane = ReferenceKnowledgeFixture.data["evidence"].find do |row|
      row["source"] == "gnomad_constraint" && row["gene_symbol"] == "ATP13A2" &&
        row.dig("payload", "mane_select") == "true"
    end

    expect(mane).to be_present, "fixture must contain a MANE row for the assertion to mean anything"
    expect(payload["gnomad_constraint_loeuf"]).to eq(mane.dig("payload", "lof.oe_ci.upper").to_f)
  end

  it "suggests ACMG criteria, with the reason attached to each" do
    with_criteria = AlleleAnnotation
      .where(analysis_run_id: run.id, source_key: AlleleAnnotation::NATIVE_SOURCE)
      .where("payload ? 'acmg_criteria'")

    expect(with_criteria.count).to be_positive

    receipt = run.tool_versions["_acmg"]
    expect(receipt["status"]).to eq("complete")
    expect(receipt["frequency_evaluated"]).to be(true)
    expect(receipt["classifications"]).to be_present

    sample = with_criteria.first.payload
    expect(sample["acmg_criteria"]).to be_an(Array).and be_present
    sample["acmg_criteria"].each do |code|
      expect(sample.dig("acmg_evidence", code, "why")).to be_present,
                                                          "#{code} was asserted with no stated reason"
    end
  end

  # The whole point of the suggester is that it produces a shortlist. If common
  # variants came back with pathogenic criteria it would be noise, and a reviewer
  # would learn to ignore it.
  #
  # Two mechanisms now keep them out, and this asserts both. The cascade excludes
  # them, so they are never candidates; and the evidence stages read only
  # candidates, so they are not assessed at all. A variant with no assessment is
  # not the same as one assessed benign, and the panel has to say so rather than
  # render an empty evidence block — but for the purposes of the shortlist, both
  # are the correct outcome.
  it "does not attach pathogenic evidence to common variants" do
    # Read as the run reads them: a common variant is no candidate, so in
    # reference mode its frequency is in the run's base snapshot, not on a row of
    # its own (RunPayloads).
    common = RunPayloads.fetch(run, run.run_variants.pluck(:allele_id))
                        .select { |_, payload| payload["gnomad_genome_all"].to_f > 0.05 }

    expect(common.size).to be_positive, "the fixture should contain common variants"

    surfaced_common = RunVariant.where(analysis_run_id: run.id, allele_id: common.keys)
                                .where.not(first_pass_ordinal: nil)
    expect(surfaced_common).to be_empty,
                               "the cascade surfaced a variant above 5% allele frequency"

    common.each do |allele_id, payload|
      criteria = Array(payload["acmg_criteria"])
      expect(criteria).not_to include("PM2", "PP3"),
                              "common variant at #{allele_id} carries #{criteria.inspect}"
      expect(payload["acmg_classification"]).to be_nil.or eq("benign").or eq("likely_benign")
    end
  end

  # The other half of the scope change: evidence is computed for the shortlist,
  # not for the genome. On the reference trio that was 20,863 alleles rather than
  # 5,279,525, and the ACMG stage alone dropped from 83 minutes.
  it "assesses the candidates and leaves the rest alone" do
    assessed = AlleleAnnotation
      .where(analysis_run_id: run.id, source_key: AlleleAnnotation::NATIVE_SOURCE)
      .where("payload ? 'acmg_classification'")
      .pluck(:allele_id)
    surfaced = run.run_variants.surfaced.pluck(:allele_id)

    expect(assessed).to be_present
    # A subset, not an equality: a candidate that draws no criterion at all has
    # nothing to write, so it carries no classification either. What the scope
    # change guarantees is the other direction — nothing outside the shortlist is
    # assessed.
    expect(assessed - surfaced).to be_empty,
                                   "assessed #{(assessed - surfaced).size} allele(s) the cascade never surfaced"
  end

  # A new run stores its catalog annotations once, in the shared cache, and only
  # its candidates get rows of their own, for the evidence stages (RunPayloads).
  it "keeps its catalog annotations in the shared cache, with rows of its own only for candidates" do
    expect(RunPayloads.base_snapshot(run)).to be_present
    own = AlleleAnnotation.where(analysis_run_id: run.id, source_key: AlleleAnnotation::NATIVE_SOURCE).pluck(:allele_id)
    candidates = run.run_variants.merge(RunVariant.enrichment_candidates).pluck(:allele_id)

    expect(own - candidates).to be_empty
    expect(own.size).to be < run.run_variants.count
    expect(run.tool_versions.dig("_annotate", "cache", "referenced")).to be(true)
  end

  it "records every stage it could not run, by name and reason" do
    # ClinVar is not loaded in the test database, and that must be visible rather
    # than look like an allele with no ClinVar record.
    expect(run.tool_versions["_clinvar"]).to include("status" => "skipped")
    expect(run.tool_versions.dig("_clinvar", "reason")).to be_present
    expect(run.tool_versions["_gene_evidence"]).to include("status" => "complete")
  end

  def allele_at(chrom, pos, ref, alt)
    Allele.joins(:run_variants).find_by!(
      run_variants: { analysis_run_id: run.id },
      chrom_label: chrom, pos: pos, ref: ref, alt: alt
    )
  end

  def payload_for(allele)
    RunPayloads.fetch(run, [ allele.id ]).fetch(allele.id)
  end
end
