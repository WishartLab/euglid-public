require "rails_helper"

# Three cascades that answer different questions. The tests that matter are the
# ones proving they stay different — and that the published one reports its own
# inapplicability rather than quietly substituting looser thresholds.
RSpec.describe FilterTemplates do
  def run_with(fields, design: AnalysisRun::TRIO)
    job = Job.create!(job_type: :vcf_file, status: :running)
    run = AnalysisRun.create!(
      job: job, assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
      annotation_provider: AnalysisRun::PROVIDER_NATIVE, study_design: design,
      available_fields: fields
    )
    run.samples.create!(name: "P", ordinal: 0, pedigree_role: Sample::PROBAND)
    run
  end

  # What an ordinary GATK-called, natively annotated trio carries.
  let(:native_fields) do
    %w[filter_status qual depth genotype_quality vaf zygosity genotype
       gnomad_exome_all gnomad_genome_all gnomad_exome_nhomalt gnomad_genome_nhomalt
       typeseq effect distance_splice_junction gene_symbol vqslod]
  end

  def unavailable_for(template, run)
    FilterTemplates.fetch(template).passes.flat_map do |pass|
      FilterSetEvaluator.new(run, pass[:definition]).evaluate.unavailable
    end.uniq
  end

  describe "the registry" do
    # Which cascades filter copy-number calls, which is what decides whether a
    # named template replaces the SNV choice or sits beside it (see
    # VariantIngestJob#cascades_for). `newgs_cnv` and `newgs_snv` are not
    # alternatives — they filter different rows by different published paragraphs.
    it "knows which of them are copy-number cascades" do
      expect(described_class.names.select { |n| described_class.cnv?(n) })
        .to contain_exactly("cnv", "newgs_cnv")
    end

    it "names every shipped template" do
      expect(described_class.names)
        .to contain_exactly("rare_disease", "newgs_snv", "giab_benchmark", "cnv", "newgs_cnv")
    end

    it "defaults to the opinionated cascade" do
      expect(described_class.fetch(nil)).to eq(FilterTemplates::RareDiseaseCascade)
    end

    it "refuses a name it does not ship rather than falling back" do
      expect { described_class.fetch("made_up") }
        .to raise_error(described_class::UnknownTemplate, /known: rare_disease/)
    end

    it "gives each template's sets distinct names, so they never overwrite each other" do
      names = described_class.names.flat_map { |n| described_class.fetch(n).passes.map { |p| p[:name] } }

      expect(names.uniq.size).to eq(names.size)
    end
  end

  describe "newgs_snv — the published methods" do
    # The whole reason it is a separate artifact. On input without VQSR scores or
    # TCAG's ranked vocabularies the published methods cannot be applied, and
    # saying so is the correct answer.
    it "reports the fields it needs when the run lacks them" do
      run = run_with(native_fields - %w[vqslod])

      expect(unavailable_for("newgs_snv", run)).to include("field:vqslod")
    end

    it "reports the TCAG priority fields the native path does not produce" do
      run = run_with(native_fields)

      expect(unavailable_for("newgs_snv", run))
        .to include("field:typeseq_priority", "field:effect_priority")
    end

    # Pass 1 and pass 3 need no TCAG field, so a GATK-called native run can
    # evaluate them even though pass 2 cannot. Partial applicability has to be
    # visible per pass, not collapsed to "the cascade failed".
    it "still evaluates the passes whose fields are present" do
      run = run_with(native_fields)
      results = described_class.fetch("newgs_snv").passes.map do |pass|
        FilterSetEvaluator.new(run, pass[:definition]).evaluate.evaluable?
      end

      expect(results).to eq([ true, false, true ])
    end

    # Two halves have to line up before pass 3 surfaces anything, and each is
    # asserted where it lives. That the *annotation* reaches 15 bp at all is
    # bioservice/tests/test_consequence_source.py, against a real ANNOVAR — it did
    # not, for either side of a junction, until 2026-09-04. This is the other half:
    # that the cascades read that window differently, and that the published one is
    # the wider. The predicate this replaces asserted the literal `15` in the JSON,
    # which is why it kept passing over an annotation that never exceeded 2.
    # A variant that clears every published predicate, so a test can fail exactly
    # one thing and see which pass notices. Defaults are chosen to sit inside all
    # three passes: DP 20, VQSLOD 20, GQ 40, VAF 0.5, de novo at 0.01% with no
    # reported homozygotes, and a synonymous variant 12 bp from a junction.
    def genotype_for(zygosity)
      { VariantCall::HET => "0/1", VariantCall::HOM_ALT => "1/1",
        VariantCall::HEMI => "1", VariantCall::HOM_REF => "0/0" }.fetch(zygosity)
    end

    def plant(run, pos:, typeseq: "exonic;splicing", effect: "synonymous SNV",
              distance: 12, depth: 20, vqslod: 20, gq: 40, vaf: 0.5, af: 0.0001,
              nhomalt: 0, filter_status: "PASS", inheritance: RunVariant::DE_NOVO,
              priority: 1, zygosity: VariantCall::HET)
      hash = Allele.canonical_hash(assembly_accession: run.assembly_accession,
        chromosome_accession: "NC_000001.11", pos: pos, ref: "A", alt: "G")
      allele = Allele.create!(assembly_accession: run.assembly_accession,
        chromosome_accession: "NC_000001.11", chrom_label: "chr1", pos: pos,
        end_pos: pos, ref: "A", alt: "G", allele_hash: hash,
        variant_class: Allele::SNV)
      RunVariant.create!(analysis_run: run, allele: allele, filter_status: filter_status,
        vqslod: vqslod, inheritance: inheritance)
      VariantCall.create!(analysis_run: run, sample: run.samples.first, allele: allele,
        zygosity: zygosity, genotype: genotype_for(zygosity), genotype_quality: gq,
        depth: depth, vaf: vaf)
      AlleleAnnotation.create!(allele: allele, analysis_run: run,
        source_key: AlleleAnnotation::NATIVE_SOURCE,
        match_method: AlleleAnnotation::MATCH_INGEST,
        # `.compact`, so `effect: nil` produces a payload with no `effect` key —
        # which is what a real annotation looks like for a purely intronic splice
        # variant. ANNOVAR reports an effect only for the exonic subset.
        payload: { "typeseq" => typeseq, "effect" => effect,
                   "distance_splice_junction" => distance,
                   "typeseq_priority" => priority, "effect_priority" => priority,
                   "gnomad_exome_all" => af, "gnomad_genome_all" => af,
                   "gnomad_exome_nhomalt" => nhomalt,
                   "gnomad_genome_nhomalt" => nhomalt }.compact)
      pos
    end

    def surfaced(template, run, pass_index = -1)
      pass = described_class.fetch(template).passes[pass_index][:definition]
      ids = FilterSetEvaluator.new(run, pass).evaluate.matched_ids
      RunVariant.where(id: ids).joins(:allele).order("alleles.pos").pluck("alleles.pos")
    end

    # F5b. ¶35 gives pass 1 five conjunctive filters, the last two being
    # "Typeseq = any exonic or splicing" and "Effect = remove synonymous SNVs".
    # Version 3 expressed them as a *union*, which admitted every splicing variant
    # including the synonymous ones — exactly the class pass 3 exists to find, so
    # after F5 made pass 3 a conjunction the two passes disagreed about it in
    # opposite directions.
    #
    # The union was not a slip. It was a workaround for the compiler behaviour the
    # first example here pins down, and the fix is to make that null case explicit
    # rather than to route around it.
    describe "pass 1's effect filter, and the null it turns on" do
      let(:effect_run) { run_with(native_fields + %w[typeseq_priority effect_priority]) }

      def matches(run, definition)
        ids = FilterSetEvaluator.new(run, definition).evaluate.matched_ids
        RunVariant.where(id: ids).joins(:allele).order("alleles.pos").pluck("alleles.pos")
      end

      # The fact the whole entry turns on, asserted rather than assumed. `->>` on a
      # missing key is SQL NULL, and `NULL NOT IN (...)` is NULL, not true — so a
      # literal reading of the paper would silently discard every intronic splice
      # variant, which is worse than the over-admission it replaced.
      it "drops a null effect under a bare not_in, and keeps it under absent" do
        plant(effect_run, pos: 100, typeseq: "splicing", effect: nil)

        expect(matches(effect_run,
                       { "field" => "effect", "op" => "not_in", "value" => [ "synonymous SNV" ] }))
          .to be_empty
        expect(matches(effect_run, { "field" => "effect", "op" => "absent" })).to eq([ 100 ])
      end

      # A JSON null and a missing key are the same to `->>`, so the fix covers
      # both — an annotator that writes an explicit null is not a second case.
      it "treats an explicit JSON null the same as a missing key" do
        plant(effect_run, pos: 100, typeseq: "splicing", effect: nil)
        AlleleAnnotation.where(analysis_run_id: effect_run.id)
                        .update_all("payload = payload || '{\"effect\": null}'::jsonb")

        expect(matches(effect_run, { "field" => "effect", "op" => "absent" })).to eq([ 100 ])
      end

      it "admits an exonic variant that is not synonymous" do
        plant(effect_run, pos: 100, typeseq: "exonic", effect: "nonsynonymous SNV")

        expect(surfaced("newgs_snv", effect_run, 0)).to eq([ 100 ])
      end

      it "removes a synonymous exonic variant, as the paper says" do
        plant(effect_run, pos: 100, typeseq: "exonic", effect: "synonymous SNV")

        expect(surfaced("newgs_snv", effect_run, 0)).to be_empty
      end

      # The one the union let through. A synonymous variant that also touches a
      # splice site is precisely what pass 3 is for, and pass 1 was surfacing it.
      it "removes a synonymous variant that also touches a splice site" do
        plant(effect_run, pos: 100, typeseq: "exonic;splicing", effect: "synonymous SNV")

        expect(surfaced("newgs_snv", effect_run, 0)).to be_empty
        # Still pass 3's, which is the whole point of removing it from pass 1.
        expect(surfaced("newgs_snv", effect_run, 2)).to eq([ 100 ])
      end

      # And the reason a literal conjunction could not be written: ANNOVAR reports
      # no effect for a variant that is not exonic, so the row it would drop is a
      # real candidate.
      it "keeps a purely intronic splice variant, whose effect is null" do
        plant(effect_run, pos: 100, typeseq: "splicing", effect: nil)

        expect(surfaced("newgs_snv", effect_run, 0)).to eq([ 100 ])
      end
    end

    # ¶35 gives pass 1 "DP >10" and pass 2 "DP >5". Version 2 read the first as
    # `>= 10` and the second as `>= 8` — the 8 is RareDiseaseCascade's relaxed
    # threshold, carried across rather than read off the paper.
    describe "read depth, as the paper states it" do
      let(:dp_run) { run_with(native_fields + %w[typeseq_priority effect_priority]) }

      # Non-synonymous, so this stays a test about depth. `plant`'s default is a
      # synonymous splice variant, which pass 1 correctly removes on effect (F5b)
      # and which would make the example pass for the wrong reason.
      it "reads pass 1's DP >10 as strictly greater" do
        plant(dp_run, pos: 100, depth: 10, typeseq: "exonic", effect: "nonsynonymous SNV")
        plant(dp_run, pos: 200, depth: 11, typeseq: "exonic", effect: "nonsynonymous SNV")

        expect(surfaced("newgs_snv", dp_run, 0)).to eq([ 200 ])
      end

      it "reads pass 2's DP >5, not the default cascade's 8" do
        plant(dp_run, pos: 100, depth: 5)
        plant(dp_run, pos: 200, depth: 6)
        plant(dp_run, pos: 300, depth: 8)

        expect(surfaced("newgs_snv", dp_run, 1)).to eq([ 200, 300 ])
      end

      # ¶34 defines the read ratio as "reads calling a variant divided by the total
      # read depth at that position", and the numerator is a per-sample AD — so the
      # paper's DP is the depth in the sample being filtered. Reading INFO/DP would
      # mean the summed depth of three samples on a merged trio, and GIAB's
      # benchmark VCFs carry no INFO/DP at all.
      it "measures depth in the proband, not at the site" do
        depth_predicates = described_class.fetch("newgs_snv").passes.map do |pass|
          pass[:definition]["all"].select { |n| n["field"] == "depth" }
        end.flatten

        expect(depth_predicates.map { |n| n["sample"] }).to all(eq("proband"))
        expect(described_class.fetch("newgs_snv").passes.map { |p| p[:definition].to_json }.join)
          .not_to include("site_depth")
      end

      # ¶35 states a DP for passes 1 and 2 and none for pass 3, so version 3
      # shipped without one. Figure 1A states DP >5 there, which is where this
      # comes from — the prose and the figure are both the method, and only one of
      # them mentions this predicate.
      it "reads pass 3's DP >5 from the figure, which the prose omits" do
        plant(dp_run, pos: 100, depth: 5)
        plant(dp_run, pos: 200, depth: 6)

        expect(surfaced("newgs_snv", dp_run, 2)).to eq([ 200 ])
      end
    end

    # ¶34: "Quality check filters for all passes included: 1) GQ>20 …; 2)
    # Reference:alternate reads ratio …; gnomAD_exome_all and gnomAD_genome_all …
    # with no reported homozygotes". Version 2 had three of these four on pass 1
    # only, so two thirds of the cascade ran without them.
    describe "the quality checks the paper applies to every pass" do
      let(:quality_run) { run_with(native_fields + %w[typeseq_priority effect_priority]) }

      def every_pass(run)
        (0..2).map { |i| surfaced("newgs_snv", run, i) }
      end

      # Two variants, not one. After F5b no single variant can satisfy both pass 1
      # and pass 3 — pass 1 removes synonymous variants and pass 3 exists for them
      # — so planting one of each keeps every example here about the quality check
      # under test rather than about the effect filter. It also makes the negative
      # cases mean something on pass 1: with only the synonymous variant they would
      # pass whether or not ¶34's checks were applied there at all.
      def plant_pair(run, **attrs)
        plant(run, pos: 100, typeseq: "exonic", effect: "nonsynonymous SNV", **attrs)
        plant(run, pos: 200, **attrs)     # plant's default: synonymous, splicing
      end

      # What the cascade surfaces when nothing is wrong. Pass 2 takes both because
      # it filters on the ranked priorities rather than on the effect string.
      def admitted = [ [ 100 ], [ 100, 200 ], [ 200 ] ]

      it "drops a variant with a reported homozygote from all three passes" do
        plant_pair(quality_run, nhomalt: 3)

        expect(every_pass(quality_run)).to eq([ [], [], [] ])
      end

      it "drops a variant below the read ratio from all three passes" do
        plant_pair(quality_run, vaf: 0.1)

        expect(every_pass(quality_run)).to eq([ [], [], [] ])
      end

      # Figure 1A's bands, which version 5 reads in full: a heterozygote at 0.95 is
      # a homozygote the caller mis-genotyped, and a homozygote at 0.55 a
      # heterozygote. Versions 3 and 4 had only the 0.25 floor and kept both.
      it "drops a heterozygote above 0.75 from all three passes" do
        plant_pair(quality_run, vaf: 0.95)

        expect(every_pass(quality_run)).to eq([ [], [], [] ])
      end

      it "keeps a heterozygote at both edges of 0.25-0.75" do
        plant(quality_run, pos: 100, typeseq: "exonic", effect: "nonsynonymous SNV", vaf: 0.25)
        plant(quality_run, pos: 300, typeseq: "exonic", effect: "nonsynonymous SNV", vaf: 0.75)

        expect(surfaced("newgs_snv", quality_run, 0)).to eq([ 100, 300 ])
      end

      it "holds a homozygote or hemizygote to 0.85, not to the heterozygote band" do
        plant(quality_run, pos: 100, typeseq: "exonic", effect: "nonsynonymous SNV",
              zygosity: VariantCall::HOM_ALT, vaf: 0.97, inheritance: RunVariant::HOM_RECESSIVE)
        plant(quality_run, pos: 200, typeseq: "exonic", effect: "nonsynonymous SNV",
              zygosity: VariantCall::HOM_ALT, vaf: 0.6, inheritance: RunVariant::HOM_RECESSIVE)
        plant(quality_run, pos: 300, typeseq: "exonic", effect: "nonsynonymous SNV",
              zygosity: VariantCall::HEMI, vaf: 1.0, inheritance: RunVariant::X_LINKED)

        expect(surfaced("newgs_snv", quality_run, 0)).to eq([ 100, 300 ])
      end

      it "drops a proband reference call whatever its VAF" do
        plant_pair(quality_run, zygosity: VariantCall::HOM_REF, vaf: 0.3)

        expect(every_pass(quality_run)).to eq([ [], [], [] ])
      end

      # 0.4% is under the flat 0.5% ceiling version 2 used on passes 2 and 3, and
      # over the 0.1% the paper sets for a de novo hypothesis.
      it "scales frequency by inheritance mode on every pass, not just the first" do
        plant_pair(quality_run, af: 0.004, inheritance: RunVariant::DE_NOVO)

        expect(every_pass(quality_run)).to eq([ [], [], [] ])
      end

      # The de novo gate relabels after the passes run, so the relabelled call
      # must meet the same cut-off it was surfaced under, or re-running the
      # passes would change what the run surfaced.
      it "holds a de novo call whose reads fail the gate to the de novo cut-off" do
        plant_pair(quality_run, af: 0.004, inheritance: RunVariant::DE_NOVO_LOW_SUPPORT)
        expect(every_pass(quality_run)).to eq([ [], [], [] ])
      end

      it "admits a de novo call whose reads fail the gate under 0.1%, as it did before the relabel" do
        plant_pair(quality_run, af: 0.0005, inheritance: RunVariant::DE_NOVO_LOW_SUPPORT)
        low_support = every_pass(quality_run)
        quality_run.run_variants.update_all(inheritance: RunVariant::DE_NOVO)

        expect(low_support).to eq(every_pass(quality_run))
        expect(low_support).to eq(admitted)
      end

      it "admits the same variants at 0.4% under a recessive hypothesis" do
        plant_pair(quality_run, af: 0.004, inheritance: RunVariant::HOM_RECESSIVE)

        expect(every_pass(quality_run)).to eq(admitted)
      end

      # The deriver emits x_linked for a hemizygous proband whose mother carries —
      # an inherited recessive story. It was in neither frequency branch, so every
      # X-linked candidate fell out of the published cascade entirely.
      it "counts x_linked as a recessive inheritance pattern" do
        plant_pair(quality_run, af: 0.004, inheritance: RunVariant::X_LINKED)

        expect(every_pass(quality_run)).to eq(admitted)
      end
    end

    # ¶35: "Third pass SNV filters were applied to identify synonymous variants in
    # splice sites … (Typeseq= any exonic or intronic splicing; Effect= synonymous
    # SNVs)". Both filters, conjunctively — the pass exists for the class the other
    # two exclude.
    describe "pass 3, which is for synonymous variants in splice sites" do
      let(:pass3_run) { run_with(native_fields) }

      it "excludes a splicing variant that is not synonymous, which pass 1 covers" do
        plant(pass3_run, pos: 100, typeseq: "exonic;splicing", effect: "nonsynonymous SNV")

        expect(surfaced("newgs_snv", pass3_run, 0)).to eq([ 100 ])
        expect(surfaced("newgs_snv", pass3_run, 2)).to be_empty
      end

      it "excludes a synonymous variant that is not in a splice site" do
        plant(pass3_run, pos: 100, typeseq: "exonic", effect: "synonymous SNV")

        expect(surfaced("newgs_snv", pass3_run, 2)).to be_empty
      end

      it "requires FILTER=PASS, the plain reading of passing all quality filters" do
        plant(pass3_run, pos: 100, filter_status: "VQSRTrancheSNP99.00to99.90")

        expect(surfaced("newgs_snv", pass3_run, 2)).to be_empty
      end

      # Figure 1A reads VQSLOD >= 0 on pass 3 and > 0 on pass 2. A boundary the
      # paper states differently in two places is not one to harmonise, so 0
      # itself is admitted here and excluded there.
      it "admits VQSLOD exactly 0, which pass 2 excludes" do
        run = run_with(native_fields + %w[typeseq_priority effect_priority])
        plant(run, pos: 100, vqslod: 0)

        expect(surfaced("newgs_snv", run, 2)).to eq([ 100 ])
        expect(surfaced("newgs_snv", run, 1)).to be_empty
      end

      # And it needs VQSLOD at all, which version 3 did not. On GIAB-style input —
      # an arbitrated cross-platform merge with no VQSR score — that makes the
      # whole published cascade inapplicable rather than two thirds of it.
      it "reports NOT EVALUATED without VQSLOD, as passes 1 and 2 already did" do
        run = run_with(native_fields - %w[vqslod])
        unavailable = FilterSetEvaluator
          .new(run, described_class.fetch("newgs_snv").passes.last[:definition])
          .evaluate.unavailable

        expect(unavailable).to include("field:vqslod")
      end
    end

    # The published method is a trio method: every pass now filters frequency by
    # the inheritance label, and InheritanceDeriver deliberately leaves a singleton
    # unstamped. "Zero candidates" and "this needs both parents" are different
    # claims and the cascade has to make the second one.
    it "reports NOT EVALUATED on a singleton rather than a count of zero" do
      run = run_with(native_fields + %w[typeseq_priority effect_priority],
                     design: AnalysisRun::SINGLETON)

      expect(unavailable_for("newgs_snv", run)).to include("field:inheritance")
    end

    describe "the splice window" do
      let(:splice_run) { run_with(native_fields) }

      it "admits a synonymous variant 12 bp from a junction, which the default does not" do
        # 12 bp is inside ANNOVAR's window, so the variant is typed exonic;splicing —
        # the shape the published pass was written for and had never once seen.
        plant(splice_run, pos: 100, typeseq: "exonic;splicing", distance: 12)

        expect(surfaced("newgs_snv", splice_run)).to eq([ 100 ])
        expect(surfaced("rare_disease", splice_run)).to be_empty
      end

      it "leaves the two cascades agreeing inside the narrower window" do
        plant(splice_run, pos: 200, typeseq: "exonic;splicing", distance: 8)

        expect(surfaced("newgs_snv", splice_run)).to eq([ 200 ])
        expect(surfaced("rare_disease", splice_run)).to eq([ 200 ])
      end

      # The distance predicate still decides on the TCAG path, where typeseq and the
      # distance come from TCAG's own table rather than from an ANNOVAR run bounded
      # at 15 — so a `exonic` row can carry a distance of any size.
      it "excludes a variant beyond the window that is not typed splicing" do
        plant(splice_run, pos: 300, typeseq: "exonic", distance: 20)

        expect(surfaced("newgs_snv", splice_run)).to be_empty
        expect(surfaced("rare_disease", splice_run)).to be_empty
      end
    end

    it "applies genotype quality to every pass, not only the first" do
      gq = described_class.fetch("newgs_snv").passes.map do |pass|
        pass[:definition].to_json.include?('"genotype_quality"')
      end

      expect(gq).to eq([ true, true, true ])
    end

    it "filters frequency by inheritance mode rather than one flat ceiling" do
      strict = described_class.fetch("newgs_snv").passes.first[:definition].to_json

      expect(strict).to include('"value":0.001')   # de novo
      expect(strict).to include('"value":0.005')   # recessive
    end
  end

  # GIAB's RTG trio (28 October): 1,812 of 4,436 candidates were alleles only a
  # parent carried, the run's one pathogenic suggestion among them, and the splice
  # pass let two calls the caller itself failed through as de novo candidates.
  describe "rare_disease version 4" do
    let(:run) do
      run_with(native_fields).tap do |r|
        r.samples.create!(name: "M", ordinal: 1, pedigree_role: Sample::MOTHER)
      end
    end

    def carry(pos, proband:, filter_status: "PASS", typeseq: "exonic", effect: "nonsynonymous SNV",
              depth: 30)
      allele = Allele.create!(assembly_accession: run.assembly_accession,
        chromosome_accession: "NC_000001.11", chrom_label: "chr1", pos: pos, end_pos: pos,
        ref: "A", alt: "G", variant_class: Allele::SNV,
        allele_hash: Allele.canonical_hash(assembly_accession: run.assembly_accession,
          chromosome_accession: "NC_000001.11", pos: pos, ref: "A", alt: "G"))
      RunVariant.create!(analysis_run: run, allele: allele, filter_status: filter_status)
      zygosity, genotype = { het: [ VariantCall::HET, "0/1" ], hemi: [ VariantCall::HEMI, "1" ],
                             ref: [ VariantCall::HOM_REF, "0/0" ], missing: [ VariantCall::MISSING, "./." ] }
                           .fetch(proband)
      VariantCall.create!(analysis_run: run, sample: run.samples.find_by(pedigree_role: Sample::PROBAND),
        allele: allele, zygosity: zygosity, genotype: genotype, genotype_quality: 40, depth: depth)
      VariantCall.create!(analysis_run: run, sample: run.samples.find_by(pedigree_role: Sample::MOTHER),
        allele: allele, zygosity: VariantCall::HET, genotype: "0/1", genotype_quality: 40, depth: 30)
      AlleleAnnotation.create!(allele: allele, analysis_run: run, source_key: AlleleAnnotation::NATIVE_SOURCE,
        match_method: AlleleAnnotation::MATCH_INGEST,
        payload: { "typeseq" => typeseq, "effect" => effect, "gnomad_exome_all" => 0.0001,
                   "gnomad_genome_all" => 0.0001 }.compact)
    end

    def surfaced_by(pass_index)
      definition = described_class.fetch("rare_disease").passes[pass_index][:definition]
      ids = FilterSetEvaluator.new(run, definition).evaluate.matched_ids
      RunVariant.where(id: ids).joins(:allele).order("alleles.pos").pluck("alleles.pos")
    end

    it "surfaces a rare coding allele only when the proband carries it" do
      carry(100, proband: :het)
      carry(200, proband: :ref)
      carry(300, proband: :missing)
      carry(400, proband: :hemi)

      expect(surfaced_by(0)).to eq([ 100, 400 ])
      expect(surfaced_by(1)).to eq([ 100, 400 ])
    end

    it "holds the splice pass to the caller's filter, and still to no depth" do
      carry(500, proband: :het, typeseq: "splicing", effect: nil)
      carry(600, proband: :het, typeseq: "splicing", effect: nil, filter_status: "AVR_0.1")
      carry(700, proband: :het, typeseq: "splicing", effect: nil, depth: 5)
      carry(800, proband: :ref, typeseq: "splicing", effect: nil)

      # 700 is below the other passes' proband depth: reaching it is what this pass is for.
      expect(surfaced_by(2)).to eq([ 500, 700 ])
    end

    it "is a new version of each pass, so a run evaluated before keeps naming what it ran" do
      expect(described_class.fetch("rare_disease").passes.map { |p| p[:version] }).to all(eq(4))
    end
  end

  describe "giab_benchmark" do
    let(:giab_fields) { native_fields + %w[info.platforms info.difficultregion] }

    it "adds GIAB's QC to every pass" do
      described_class.fetch("giab_benchmark").passes.each do |pass|
        json = pass[:definition].to_json
        expect(json).to include("info.platforms"), "#{pass[:name]} lost the platform gate"
        expect(json).to include("info.difficultregion")
      end
    end

    it "evaluates on a GIAB run" do
      run = run_with(giab_fields)

      expect(unavailable_for("giab_benchmark", run)).to be_empty
    end

    # The reason this is a separate template and not an edit to the default:
    # these fields exist only in GIAB's files.
    it "reports unavailable on an ordinary VCF, which is why it is not the default" do
      run = run_with(native_fields)

      expect(unavailable_for("giab_benchmark", run)).to include("field:info.platforms")
      expect(unavailable_for("rare_disease", run)).to be_empty
    end

    # One source of truth for the biology. If the default's splice window moves,
    # the GIAB variant must move with it rather than silently keeping the old one.
    it "tracks the default's thresholds rather than copying them" do
      allow(FilterTemplates::RareDiseaseCascade).to receive(:passes).and_return(
        [ { name: "euglid_default_strict", version: 9, label: "L", description: "D",
            definition: { "all" => [ { "field" => "qual", "op" => "gte", "value" => 4242 } ] } } ]
      )

      json = described_class.fetch("giab_benchmark").passes.first[:definition].to_json
      expect(json).to include("4242")
    end
  end

  # The bug the first whole-trio run found. Pass 1 filtered both gnomAD datasets;
  # passes 2 and 3 filtered only the exome, so 3,295 variants absent from gnomAD
  # exomes went through `lt_or_null` and turned out to be common in genomes —
  # median AF 0.259. They were 5,013 of 6,483 surfaced candidates, and ACMG
  # immediately called every one of them benign. 77% of the shortlist was noise
  # produced by one missing predicate.
  describe "frequency ceilings cover both gnomAD datasets" do
    def frequency_fields(node)
      case node
      when Hash
        return [ node["field"] ] if node["field"].to_s.start_with?("gnomad_") &&
                                    node["field"].to_s.end_with?("_all")

        node.values.flat_map { |v| frequency_fields(v) }
      when Array then node.flat_map { |v| frequency_fields(v) }
      else []
      end
    end

    # Applies to every shipped cascade: a rarity filter that consults one dataset
    # is not a rarity filter, whichever template wrote it.
    described_class.names.each do |template|
      it "#{template} never filters on one dataset alone" do
        described_class.fetch(template).passes.each do |pass|
          fields = frequency_fields(pass[:definition]).uniq
          next if fields.empty?

          expect(fields).to include("gnomad_exome_all", "gnomad_genome_all"),
                            "#{pass[:name]} filters on #{fields.inspect}"
        end
      end
    end
  end

  describe "versioning" do
    # Deriving giab_benchmark from the default while pinning its version to 1
    # would let a change to the default silently rewrite what a published v1
    # meant.
    it "moves the derived GIAB cascade whenever the default moves" do
      default = described_class.fetch("rare_disease").passes.map { |p| p[:version] }
      giab = described_class.fetch("giab_benchmark").passes.map { |p| p[:version] }

      expect(giab).to eq(default)
    end

    it "keeps the default cascade's passes on one version" do
      versions = described_class.fetch("rare_disease").passes.map { |p| p[:version] }.uniq

      expect(versions.size).to eq(1)
    end
  end

  describe "seeding" do
    it "is idempotent and does not duplicate sets" do
      described_class.names.each { |n| described_class.fetch(n).upsert! }
      before = FilterSet.count
      described_class.names.each { |n| described_class.fetch(n).upsert! }

      expect(FilterSet.count).to eq(before)
      expect(before).to eq(15)  # five templates, three passes each
    end

    # definition_hash is what lets a published run name exactly what it ran.
    it "gives semantically different cascades different hashes" do
      hashes = described_class.names.map do |n|
        described_class.fetch(n).upsert!.map { |s| s[:filter_set].definition_hash }
      end.flatten

      expect(hashes.uniq.size).to eq(hashes.size)
    end
  end
end
