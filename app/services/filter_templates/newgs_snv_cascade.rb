module FilterTemplates
  # The published NeWGS eMethods, reproduced as a filter set.
  #
  # This is not EUGLID's recommendation — that is RareDiseaseCascade. This exists
  # so a run can name the published methods and be checked against them, which is
  # what makes the comparison in a paper reproducible rather than asserted.
  #
  # **It will report NOT EVALUATED on some input, and that is the point.** Two of
  # the published predicates need fields not every VCF carries:
  #
  #   vqslod             GATK's VQSR log-odds. Present in any GATK-called VCF;
  #                      absent from GIAB's benchmark releases, which are an
  #                      arbitrated merge across platforms rather than one
  #                      caller's output, and so have no VQSR score to report.
  #   typeseq_priority   TCAG's ranked consequence vocabularies. Present in a
  #   effect_priority    TCAG annotated table; the native ANNOVAR path does not
  #                      produce them and this pipeline does not invent a ranking
  #                      and label it TCAG's.
  #
  # A pass naming a field the run lacks reports `unavailable_fields` rather than
  # a count. "These published methods cannot be applied to this input" is a true
  # and useful statement; quietly substituting looser thresholds and reporting a
  # number as though the methods had been followed is not.
  #
  # The eMethods are two paragraphs, and both of them are load-bearing. ¶34 names
  # the quality checks that apply to **every** pass; ¶35 names what each pass adds.
  # Version 2 read only ¶35, so three of ¶34's four checks appeared on pass 1 alone
  # — passes 2 and 3 ran without the read-ratio, without the no-homozygotes rule,
  # and against a flat 0.5% frequency where the paper scales it by inheritance
  # mode. Version 3 applies ¶34 across all three, which is `all_pass_quality`.
  #
  # Divergences from the paper, each deliberate and each visible here:
  #
  #   * The published ref:alt read ratio is read as the proband's VAF, which
  #     VcfTableIngester derives from AD — the same measurement, since the grammar
  #     has no field-to-field operator. Since version 5 it carries Figure 1A's
  #     bands (het 0.25-0.75, hom >= 0.85), not only the 0.25 floor; see
  #     `allele_balance`.
  #   * The published frequency cut-offs are per inheritance mode — 0.1% for de
  #     novo, 0.5% for recessive — expressed here as an `any` over the inheritance
  #     label the deriver stamps. Since ¶34 applies it to every pass, a run whose
  #     design carries no inheritance now reports NOT EVALUATED on all three rather
  #     than surfacing nothing: the deriver deliberately leaves those runs
  #     unstamped, and "no candidates" is a different claim from "this method needs
  #     both parents". A duo is stamped, so it evaluates — but its labels
  #     (`from_tested_parent`, `not_from_tested_parent`) are in neither branch,
  #     because a duo cannot support a de novo or a phased recessive hypothesis and
  #     mapping it onto one would be inventing a result.
  #   * `de_novo_low_support` counts as a de novo hypothesis for the 0.1% cut-off,
  #     as `de_novo_unconfirmed` does. The de novo gate relabels `de_novo` calls
  #     whose reads fail slivar's test, and it runs after the passes, so a label
  #     outside both branches would drop those rows the next time the passes ran
  #     where they survived this time. Whether such a call is believed is the
  #     label's and the ranking's to say, not the frequency cut-off's. Added in
  #     strict v6, relaxed v5 and splice/synonymous v6.
  #   * `x_linked` counts as a recessive inheritance pattern for the 0.5% cut-off.
  #     The deriver emits it for a hemizygous proband whose mother carries — an
  #     inherited recessive story by any reading — and leaving it out of both
  #     branches dropped every X-linked candidate the published cascade saw.
  #   * **DP is the proband's depth at the position, not `INFO/DP`.** ¶34 defines
  #     the read ratio as "number of reads calling a variant divided by the total
  #     read depth at that position", and the numerator is a per-sample AD, so the
  #     paper's DP is the depth in the sample being filtered. Reading `INFO/DP`
  #     instead would break two ways: GIAB's benchmark VCFs carry no `INFO/DP` at
  #     all (they name it `DPSum`), so both passes would report NOT EVALUATED on
  #     the dataset this pipeline validates against; and on a merged trio VCF
  #     `INFO/DP` is the depth summed over three samples, so "DP >10" would mean
  #     roughly 3 per sample. One field would mean two different things depending
  #     on input shape, which is the drift this cascade exists to rule out.
  #   * Pass 3's DP and VQSLOD come from **Figure 1A**, not from ¶35. The prose
  #     gives a DP for passes 1 and 2 and none for pass 3, and mentions no VQSLOD
  #     there at all — version 3 shipped without either rather than choose values
  #     the text did not state. The figure states both: DP >5 and VQSLOD >=0. It
  #     also settles what version 3 had to infer, that the pass is a conjunction of
  #     typeseq and effect rather than a union. Where the figure and the prose can
  #     both be satisfied, both are; where only the figure speaks, it is the source.
  #   * Pass 3's VQSLOD is `>= 0` where pass 2's is `> 0`, as the figure has it. A
  #     boundary a paper states differently in two places is not one to harmonise
  #     on the reader's behalf.
  #
  # Version 4 of pass 1 (F5b) stops that pass admitting the class pass 3 exists
  # for. ¶35 gives five conjunctive filters, the last two being "Typeseq = any
  # exonic or splicing" and "Effect = remove synonymous SNVs"; version 3 expressed
  # them as a union, whose first branch took every splicing variant including the
  # synonymous ones. After F5 made pass 3 a conjunction, the two passes disagreed
  # about that class in opposite directions.
  #
  # The union was a workaround, not a slip. `effect` is null for a purely intronic
  # splice variant — ANNOVAR reports an effect only for the exonic subset — and a
  # bare `effect not_in [SYNONYMOUS]` compiles to `NOT IN`, which is NULL for a
  # null and drops the row. A literal reading of the paper would therefore have
  # discarded every intronic splice variant, which is worse than over-admitting.
  # Version 4 keeps the conjunction and makes the null an explicit branch, so both
  # readings are satisfied at once. `filter_templates_spec` pins the compiler
  # behaviour that decides it, so nobody has to re-derive why the shape is odd.
  module NewgsSnvCascade
    module_function

    CODING = %w[exonic exonic;splicing].freeze
    # ¶35 pass 1's "any exonic or splicing". Wider than CODING by the bare
    # `splicing` value ANNOVAR gives a variant that touches a junction from the
    # intronic side — which pass 1 must keep, and which is exactly the row the
    # null-effect problem below would otherwise drop.
    EXONIC_OR_SPLICING = (CODING + %w[splicing]).freeze
    SYNONYMOUS = "synonymous SNV".freeze

    # Genotype quality on every pass, not just the first.
    def genotype_quality
      { "field" => "genotype_quality", "op" => "gte", "value" => 20, "sample" => "proband" }
    end

    # Figure 1A's read-ratio bands, which ¶34 names without numbers: a heterozygote
    # needs 0.25 <= alt reads / depth <= 0.75, a homozygote 0.85 or more. Versions 3
    # and 4 carried only the 0.25 floor, so a "het" at 0.95 (a homozygote the caller
    # mis-genotyped) and a "hom" at 0.55 (a heterozygote) both passed. A hemizygous
    # call is held to the homozygote band: on a male's X every read should carry
    # the allele. Any other proband genotype, a reference call or a no-call, fails
    # both branches, which is right — neither carries the variant being filtered.
    def allele_balance
      { "any" => [
        { "all" => [
          { "field" => "zygosity", "op" => "eq", "value" => VariantCall::HET, "sample" => "proband" },
          { "field" => "vaf", "op" => "gte", "value" => 0.25, "sample" => "proband" },
          { "field" => "vaf", "op" => "lte", "value" => 0.75, "sample" => "proband" }
        ] },
        { "all" => [
          { "field" => "zygosity", "op" => "in", "value" => [ VariantCall::HOM_ALT, VariantCall::HEMI ],
            "sample" => "proband" },
          { "field" => "vaf", "op" => "gte", "value" => 0.85, "sample" => "proband" }
        ] }
      ] }
    end

    # ¶34, "Quality check filters for all passes": GQ >20, the ref:alt read ratio,
    # and a gnomAD frequency scaled by inheritance mode with no reported
    # homozygotes. Everything a pass adds on top of this comes from ¶35.
    def all_pass_quality
      [
        genotype_quality,
        allele_balance,
        # "No reported homozygotes" — a healthy-population homozygote argues
        # against a fully penetrant recessive allele. Expressible only since the
        # gnomAD stage began carrying nhomalt.
        { "field" => "gnomad_exome_nhomalt", "op" => "lt_or_null", "value" => 1 },
        { "field" => "gnomad_genome_nhomalt", "op" => "lt_or_null", "value" => 1 },
        frequency_by_inheritance
      ]
    end

    # The published cut-off depends on the mode of inheritance being tested:
    # 0.1% for a de novo hypothesis, 0.5% for a recessive one.
    def frequency_by_inheritance
      { "any" => [
        { "all" => [
          { "field" => "inheritance", "op" => "in",
            "value" => [ RunVariant::DE_NOVO, RunVariant::DE_NOVO_UNCONFIRMED, RunVariant::DE_NOVO_LOW_SUPPORT ] },
          { "field" => "gnomad_exome_all", "op" => "lt_or_null", "value" => 0.001 },
          { "field" => "gnomad_genome_all", "op" => "lt_or_null", "value" => 0.001 }
        ] },
        { "all" => [
          { "field" => "inheritance", "op" => "in",
            "value" => [ RunVariant::HOM_RECESSIVE, RunVariant::COMP_HET,
                         RunVariant::MATERNAL, RunVariant::PATERNAL, RunVariant::INHERITED,
                         RunVariant::X_LINKED ] },
          { "field" => "gnomad_exome_all", "op" => "lt_or_null", "value" => 0.005 },
          { "field" => "gnomad_genome_all", "op" => "lt_or_null", "value" => 0.005 }
        ] }
      ] }
    end

    def passes
      [
        {
          name: "newgs_snv_strict", version: 6, label: "NeWGS strict",
          description: "Published pass 1: FILTER=PASS, DP >10, VQSLOD >10, coding " \
                       "or splicing excluding synonymous, plus the all-pass quality " \
                       "checks (GQ >20, het VAF 0.25-0.75 or hom VAF >=0.85, no " \
                       "reported homozygotes, frequency by inheritance mode).",
          definition: {
            "all" => [
              # ¶35 pass 1, in the order the paper numbers them.
              { "field" => "filter_status", "op" => "eq", "value" => "PASS" },
              { "field" => "depth", "op" => "gt", "value" => 10, "sample" => "proband" },
              { "field" => "vqslod", "op" => "gt", "value" => 10 },
              { "field" => "typeseq", "op" => "in", "value" => EXONIC_OR_SPLICING },
              # "Effect = remove synonymous SNVs", with the null case made
              # explicit. A bare `not_in` compiles to `NOT IN`, which is NULL for
              # a null effect and drops the row — and ANNOVAR reports no effect at
              # all for a variant that is not exonic, so that would silently
              # discard every intronic splice variant. Spelling the null branch out
              # is what lets the two filters be the conjunction the paper states.
              { "any" => [
                { "field" => "effect", "op" => "absent" },
                { "field" => "effect", "op" => "not_in", "value" => [ SYNONYMOUS ] }
              ] },
              *all_pass_quality
            ]
          }
        },
        {
          name: "newgs_snv_relaxed", version: 5, label: "NeWGS relaxed",
          description: "Published pass 2: FILTER=PASS, DP >5, VQSLOD >0, ranked " \
                       "consequence priorities, plus the all-pass quality checks.",
          definition: {
            "all" => [
              # ¶35 pass 2. DP >5, not the 8 carried over from the default cascade.
              { "field" => "filter_status", "op" => "eq", "value" => "PASS" },
              { "field" => "depth", "op" => "gt", "value" => 5, "sample" => "proband" },
              { "field" => "vqslod", "op" => "gt", "value" => 0 },
              # The ranked vocabularies the paper filters on. Lower is more severe
              # in TCAG's encoding.
              { "field" => "typeseq_priority", "op" => "lte", "value" => 3 },
              { "field" => "effect_priority", "op" => "lte", "value" => 5 },
              *all_pass_quality
            ]
          }
        },
        {
          name: "newgs_snv_splice_synonymous", version: 6, label: "NeWGS splice / synonymous",
          description: "Published pass 3: FILTER=PASS, DP >5, VQSLOD >=0, synonymous " \
                       "variants in splice sites — splicing typeseq AND synonymous " \
                       "effect, within 15 bp of a junction — plus the all-pass " \
                       "quality checks.",
          definition: {
            "all" => [
              # Figure 1A, which states pass 3's filters where ¶35 only describes
              # them in prose. Two of them are not in the prose at all: the eMethods
              # give a DP for passes 1 and 2 and none for pass 3, and mention no
              # VQSLOD. Version 3 therefore shipped without either, on the reasoning
              # that choosing values would be putting numbers in the paper's mouth.
              # The figure had the numbers. It also settles the reading version 3
              # inferred — typeseq AND effect, not a union.
              { "field" => "filter_status", "op" => "eq", "value" => "PASS" },
              { "field" => "depth", "op" => "gt", "value" => 5, "sample" => "proband" },
              # `gte`, not the `gt` of passes 1 and 2. The figure reads VQSLOD >= 0
              # here and > 0 on pass 2, and a boundary a paper states differently in
              # two places is not one to quietly harmonise.
              { "field" => "vqslod", "op" => "gte", "value" => 0 },
              # ¶35 pass 3: "to identify synonymous variants in splice sites …
              # (Typeseq= any exonic or intronic splicing; Effect= synonymous
              # SNVs)". Both filters, conjunctively, as in passes 1 and 2 — this
              # pass exists for the class the other two exclude, so an `any` here
              # would re-surface every non-synonymous splicing variant they
              # already cover.
              { "field" => "typeseq", "op" => "contains", "value" => "splicing" },
              { "field" => "effect", "op" => "eq", "value" => SYNONYMOUS },
              # The paper folds the 15 bp window into the Typeseq definition (¶35
              # pass 1: "core splicing sites (within 15 bp …)"). Since F3 that is
              # true of the native annotation itself, so this predicate is a
              # no-op there and a real bound on the TCAG path, where the distance
              # comes from TCAG's column rather than a bounded ANNOVAR run.
              { "field" => "distance_splice_junction", "op" => "lte", "value" => 15 },
              *all_pass_quality
            ]
          }
        }
      ]
    end

    def upsert! = FilterTemplates.upsert!(passes)
  end
end
