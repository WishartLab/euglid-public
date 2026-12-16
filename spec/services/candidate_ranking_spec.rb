require "rails_helper"

# The order a 2,567-row candidate list is read in. Before this, that list came
# back in `first_pass_ordinal, allele_id` order — which pass surfaced it, then
# whatever sequence the ingest assigned — and the reviewer read all of it.
RSpec.describe CandidateRanking do
  describe "the class ordering" do
    # The invariant that matters, in both directions. `CLASS_ORDER` and
    # `VariantClassificationFilter::ALL` are two orderings of one vocabulary, and
    # a bucket added to one and not the other would either sort into the ELSE
    # bin (silently last) or name a bucket nothing can produce.
    it "covers exactly the buckets the classification filter can produce" do
      expect(described_class::CLASS_ORDER).to match_array(VariantClassificationFilter::ALL)
    end

    # The deliberate divergence from legend order, and the reason for it. A
    # variant nothing classified is not a benign variant — the same reasoning
    # that shows `unclassified` by default and hides the benign classes.
    it "sorts unclassified above the benign end, not last" do
      order = described_class::CLASS_ORDER
      expect(order.index(VariantClassificationFilter::UNCLASSIFIED))
        .to be < order.index(VariantClassificationFilter::LIKELY_BENIGN)
      expect(order.index(VariantClassificationFilter::UNCLASSIFIED))
        .to be < order.index(VariantClassificationFilter::BENIGN)
      # ...and this is what makes it a divergence rather than a copy.
      expect(VariantClassificationFilter::ALL.last)
        .to eq(VariantClassificationFilter::UNCLASSIFIED)
    end

    it "leads with pathogenic and keeps conflicting out of it" do
      order = described_class::CLASS_ORDER
      expect(order.first).to eq(VariantClassificationFilter::PATHOGENIC)
      expect(order.index(VariantClassificationFilter::CONFLICTING))
        .to be > order.index(VariantClassificationFilter::LIKELY_PATHOGENIC)
    end
  end

  describe "the inheritance ordering" do
    # The one ordering decision here that is not obvious. `de_novo_unconfirmed`
    # is the label the deriver emits precisely when a parent was a no-call and
    # absence could *not* be proven; ranking it above a proven biallelic finding
    # would promote the hypothesis the pipeline has explicitly declined to confirm.
    it "puts a proven recessive finding above an unconfirmed de novo" do
      sql = described_class::INHERITANCE_SQL
      expect(sql.index(RunVariant::HOM_RECESSIVE)).to be < sql.index(RunVariant::DE_NOVO_UNCONFIRMED)
      expect(sql.index("'#{RunVariant::DE_NOVO}'")).to be < sql.index(RunVariant::HOM_RECESSIVE)
    end

    # Both parents called reference, but the reads fail slivar's test: no better
    # established than a parent's no-call, so it ranks with it.
    it "ranks a de novo whose reads fail the gate with the unconfirmed de novo" do
      sql = described_class::INHERITANCE_SQL
      expect(sql).to match(/IN \('#{RunVariant::DE_NOVO_UNCONFIRMED}', '#{RunVariant::DE_NOVO_LOW_SUPPORT}'\) THEN 2/)
    end

    it "counts only the compound-het statuses that actually establish trans" do
      sql = described_class::INHERITANCE_SQL
      RunVariant::COMP_HET_TRANS.each { |status| expect(sql).to include(status) }
      expect(sql).not_to include(RunVariant::COMP_HET_UNPHASED)
    end
  end

  describe ".requested" do
    it "accepts the three orders and falls back to evidence for anything else" do
      expect(described_class.requested("pass")).to eq(described_class::PASS)
      expect(described_class.requested("POSITION")).to eq(described_class::POSITION)
      expect(described_class.requested(nil)).to eq(described_class::EVIDENCE)
      expect(described_class.requested("nonsense")).to eq(described_class::EVIDENCE)
    end

    # A submitter who gave the patient's phenotype gets the list ranked against
    # it without asking; a run Exomiser never ranked is never said to be.
    it "defaults to Exomiser's order on a run that has one, and only there" do
      ranked = AnalysisRun.new(available_fields: %w[exomiser_rank])
      unranked = AnalysisRun.new(available_fields: %w[acmg_classification])

      expect(described_class.requested(nil, ranked)).to eq(described_class::EXOMISER)
      expect(described_class.requested("evidence", ranked)).to eq(described_class::EVIDENCE)
      expect(described_class.requested(nil, unranked)).to eq(described_class::EVIDENCE)
      expect(described_class.requested("exomiser", unranked)).to eq(described_class::EVIDENCE)
      expect(described_class.available(ranked)).to include(described_class::EXOMISER)
      expect(described_class.available(unranked)).not_to include(described_class::EXOMISER)
    end
  end

  describe "ordering real rows" do
    let(:job) { Job.create!(job_type: :vcf_file, status: :completed) }
    let(:run) do
      AnalysisRun.create!(
        job: job, assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
        annotation_provider: AnalysisRun::PROVIDER_NATIVE, study_design: AnalysisRun::TRIO,
        available_fields: %w[acmg_classification phenotype_match gnomad_genome_all gnomad_exome_all]
      )
    end

    def plant(pos:, payload: {}, inheritance: nil, ordinal: 1)
      hash = Allele.canonical_hash(assembly_accession: run.assembly_accession,
        chromosome_accession: "NC_000001.11", pos: pos, ref: "A", alt: "G")
      allele = Allele.create!(assembly_accession: run.assembly_accession,
        chromosome_accession: "NC_000001.11", chrom_label: "chr1", pos: pos, end_pos: pos,
        ref: "A", alt: "G", allele_hash: hash, variant_class: Allele::SNV)
      RunVariant.create!(analysis_run: run, allele: allele, inheritance: inheritance,
                         first_pass_ordinal: ordinal, first_pass_template: FilterTemplates::DEFAULT)
      AlleleAnnotation.create!(allele: allele, analysis_run: run,
                               source_key: AlleleAnnotation::NATIVE_SOURCE, payload: payload)
      allele
    end

    def ordered = described_class.apply(run.run_variants.surfaced, run, described_class::EVIDENCE)
                                 .pluck(:allele_id)

    it "leads with the pathogenic call whatever pass surfaced it" do
      benign = plant(pos: 100, payload: { "acmg_classification" => "benign" }, ordinal: 1)
      pathogenic = plant(pos: 200, payload: { "acmg_classification" => "pathogenic" }, ordinal: 3)

      expect(ordered.first).to eq(pathogenic.id)
      expect(ordered.last).to eq(benign.id)
    end

    it "breaks a classification tie on the patient's phenotype" do
      no_fit = plant(pos: 100, payload: { "acmg_classification" => "uncertain_significance",
                                          "phenotype_match" => nil })
      fits = plant(pos: 200, payload: { "acmg_classification" => "uncertain_significance",
                                        "phenotype_match" => { "terms" => [ "HP:0001250" ] } })

      expect(ordered).to eq([ fits.id, no_fit.id ])
    end

    # Decided 2026-12-07: a likely artifact keeps its class but sorts after
    # every other row, in every order.
    it "sinks a likely artifact below everything else, in every order" do
      artifact = plant(pos: 100, payload: { "acmg_classification" => "pathogenic", "call_verdict" => "likely_artifact" },
                       ordinal: 1)
      checked = plant(pos: 200, payload: { "acmg_classification" => "benign", "call_verdict" => "check_reads" }, ordinal: 3)
      unjudged = plant(pos: 300, payload: { "acmg_classification" => "benign" }, ordinal: 2)

      described_class::ORDERS.each do |order|
        ids = described_class.apply(run.run_variants.surfaced, run, order).pluck(:allele_id)
        expect(ids.last).to eq(artifact.id), "#{order} put the artifact at #{ids.index(artifact.id)}"
        expect(ids).to include(checked.id, unjudged.id)
      end
    end

    it "breaks a phenotype tie on inheritance, de novo first" do
      inherited = plant(pos: 100, inheritance: RunVariant::INHERITED)
      de_novo = plant(pos: 200, inheritance: RunVariant::DE_NOVO)

      expect(ordered).to eq([ de_novo.id, inherited.id ])
    end

    # `lt_or_null`'s reasoning as an ORDER BY: absent from gnomAD is more
    # interesting than rare, not less.
    it "puts a variant absent from gnomAD ahead of a rare one" do
      rare = plant(pos: 100, payload: { "gnomad_genome_all" => 0.0004 })
      novel = plant(pos: 200, payload: {})

      expect(ordered).to eq([ novel.id, rare.id ])
    end

    # The discriminating case, and the only one there is. LEAST and GREATEST both
    # ignore NULLs, so they agree wherever a single dataset answered — an example
    # built on an absent exome frequency passes under either and tests nothing.
    # They differ only when both datasets answered and disagree, and there the
    # higher number is the population: this allele is carried by a quarter of
    # gnomAD's genomes and must not lead a rare-disease list on the strength of the
    # smaller, capture-biased exome number.
    it "reads the highest frequency across datasets, not the lowest" do
      common_in_genomes = plant(pos: 100, payload: { "gnomad_exome_all" => 0.0001,
                                                     "gnomad_genome_all" => 0.26 })
      genuinely_rare = plant(pos: 200, payload: { "gnomad_exome_all" => 0.0004,
                                                  "gnomad_genome_all" => 0.0004 })

      expect(ordered).to eq([ genuinely_rare.id, common_in_genomes.id ])
    end

    # ...and the case that is *not* discriminating, pinned so nobody "simplifies"
    # the rule back to one dataset. Both functions handle this one; a single-key
    # payload still has to rank on the key that exists.
    it "ranks on whichever dataset answered when only one did" do
      common = plant(pos: 100, payload: { "gnomad_genome_all" => 0.26 })
      rare = plant(pos: 200, payload: { "gnomad_exome_all" => 0.0004 })

      expect(ordered).to eq([ rare.id, common.id ])
    end

    # The payload is schemaless and the values in it come from a submitted file.
    # Postgres raises on the first row whose "frequency" is not a number, and it
    # may evaluate the cast on rows another term would have decided.
    it "does not raise on a non-numeric frequency, and sorts it with the unknowns" do
      odd = plant(pos: 100, payload: { "gnomad_genome_all" => "." })
      rare = plant(pos: 200, payload: { "gnomad_genome_all" => 0.01 })

      expect { ordered }.not_to raise_error
      expect(ordered).to eq([ odd.id, rare.id ])
    end

    it "composes with the classification filter rather than duplicating its join" do
      plant(pos: 100, payload: { "acmg_classification" => "pathogenic" })
      plant(pos: 200, payload: { "acmg_classification" => "benign" })

      scope = VariantClassificationFilter.apply(
        run.run_variants.surfaced, run, [ VariantClassificationFilter::PATHOGENIC ]
      )
      # Both go through CandidateAnnotationJoin. Two spellings of the same LEFT
      # JOIN would collide on the `vcf_ann` alias and raise here rather than
      # returning a wrong answer.
      expect { described_class.apply(scope, run, described_class::EVIDENCE).to_a }.not_to raise_error
      expect(described_class.apply(scope, run, described_class::EVIDENCE).count).to eq(1)
    end

    describe "in Exomiser's order" do
      def by_exomiser = described_class.apply(run.run_variants.surfaced, run, described_class::EXOMISER).pluck(:allele_id)

      it "reads the best-ranked gene first, whatever its classification" do
        pathogenic = plant(pos: 100, payload: { "acmg_classification" => "pathogenic", "exomiser_rank" => 4 })
        fits = plant(pos: 200, payload: { "acmg_classification" => "uncertain_significance", "exomiser_rank" => 1 })

        expect(by_exomiser).to eq([ fits.id, pathogenic.id ])
      end

      it "puts a gene's contributing variant before its others, then the higher variant score" do
        low = plant(pos: 100, payload: { "exomiser_rank" => 2, "exomiser_contributing" => false, "exomiser_variant_score" => 0.99 })
        counted = plant(pos: 200, payload: { "exomiser_rank" => 2, "exomiser_contributing" => true, "exomiser_variant_score" => 0.4 })
        high = plant(pos: 300, payload: { "exomiser_rank" => 2, "exomiser_contributing" => true, "exomiser_variant_score" => 0.9 })

        expect(by_exomiser).to eq([ high.id, counted.id, low.id ])
      end

      it "sorts what Exomiser did not rank after everything it did, in the evidence order" do
        unranked_vus = plant(pos: 100, payload: { "acmg_classification" => "uncertain_significance", "exomiser_rank" => nil })
        unranked_pathogenic = plant(pos: 200, payload: { "acmg_classification" => "pathogenic" })
        ranked = plant(pos: 300, payload: { "acmg_classification" => "benign", "exomiser_rank" => 250 })

        expect(by_exomiser).to eq([ ranked.id, unranked_pathogenic.id, unranked_vus.id ])
      end

      it "does not raise on a rank that is not a number" do
        plant(pos: 100, payload: { "exomiser_rank" => "first" })
        ranked = plant(pos: 200, payload: { "exomiser_rank" => 3 })

        expect(by_exomiser.first).to eq(ranked.id)
      end
    end

    it "restores the previous order on sort=pass" do
      third = plant(pos: 100, payload: { "acmg_classification" => "pathogenic" }, ordinal: 3)
      first = plant(pos: 200, payload: { "acmg_classification" => "benign" }, ordinal: 1)

      by_pass = described_class.apply(run.run_variants.surfaced, run, described_class::PASS)
      expect(by_pass.pluck(:allele_id)).to eq([ first.id, third.id ])
    end
  end

  describe ".availability" do
    let(:job) { Job.create!(job_type: :vcf_file, status: :completed) }

    def run_with(fields, design: AnalysisRun::TRIO)
      AnalysisRun.create!(
        job: job, assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
        annotation_provider: AnalysisRun::PROVIDER_NATIVE, study_design: design,
        available_fields: fields
      )
    end

    # A term with no input ties across every row and the next term decides — it
    # cannot misorder anything. But a list that fell through to pass order because
    # nothing was ever annotated looks exactly like a ranked one, and only this
    # says which happened.
    it "reports each term against what the run actually carries" do
      bare = described_class.availability(run_with([]))
      expect(bare).to eq(classification: false, phenotype: false, inheritance: true, frequency: false,
                         call_confidence: false)

      full = described_class.availability(
        run_with(%w[acmg_classification phenotype_match gnomad_exome_all call_verdict])
      )
      expect(full).to eq(classification: true, phenotype: true, inheritance: true, frequency: true,
                         call_confidence: true)
    end

    it "reports inheritance as unavailable where the deriver never stamps" do
      expect(described_class.availability(run_with([], design: AnalysisRun::SINGLETON)))
        .to include(inheritance: false)
    end

    # A copy-number run reaches no ACMG classification by design — the framework
    # is declined — and is scored under ClinGen instead. The sort has to see that
    # column or every CNV run reports "not ranked by classification".
    it "counts a ClinGen CNV classification as a classification" do
      expect(described_class.availability(run_with(%w[cnv_classification])))
        .to include(classification: true)
    end
  end
end
