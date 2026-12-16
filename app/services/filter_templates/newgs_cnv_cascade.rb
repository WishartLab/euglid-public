module FilterTemplates
  # The published NeWGS CNV methods, reproduced as a filter set — the copy-number
  # counterpart to NewgsSnvCascade, and for the same reason: so a run can name the
  # published methods and be checked against them.
  #
  # The eMethods state all three passes in one paragraph:
  #
  #   Pass 1  erds_50percOverlap < 0.1; cnvnator_50percOverlap < 0.1;
  #           Gene_symbol not blank; Exon_symbol not blank
  #   Pass 2  erds_50percOverlap < 0.1; cnvnator_50percOverlap < 0.1;
  #           Gene_symbol not blank; OMIM_Morbid not blank
  #   Pass 3  "compared to SNV data to identify variants with autosomal recessive
  #           inheritance, where if we identified a heterozygous CNV, we searched
  #           SNV data to identify a heterozygous SNV occurring in the same gene"
  #
  # **The two frequency fields are TCAG's, not a population database's.** They are
  # the frequency of a 50%-reciprocal, type-matched overlap in the lab's *own*
  # sequenced parents. gnomAD-SV cannot stand in and this cascade does not let it:
  # the filter exists because a call recurring in this lab's parents is more likely
  # an artifact of this lab's pipeline than a rare event, which is a claim only the
  # internal cohort can support. On any input without a TCAG CNV report both passes
  # report NOT EVALUATED — the same answer `newgs_snv` gives a VCF with no VQSLOD,
  # and for the same reason. E8 would let EUGLID compute an equivalent from its own
  # accumulated runs; until then the fields come from the file or not at all.
  #
  # Divergences from the paper, each deliberate and each visible here:
  #
  #   * **Pass 2 reads TCAG's own `OMIM_Morbid` column** (version 2). The report
  #     carries it, AnnotationProfiles::TcagCnv maps it to `omim_morbid`, and a
  #     blank cell is left absent, so `present` is the published "not blank".
  #     Version 1 substituted the curated disease-gene union (`disease_ids`) on
  #     the grounds that OMIM was loaded nowhere — but that field comes from
  #     GeneEvidenceRunAnnotator, which never runs over a TCAG table, so version 1
  #     reported NOT EVALUATED on every report it was written for. EUGLID's own
  #     OMIM load (`omim_phenotypes`, tracker E11) serves VCF runs and is not
  #     substituted here: the published method used the morbid map TCAG annotated
  #     with, and that is the one in the file.
  #   * **Pass 3 is expressed as `comp_het_status`.** The paper describes the
  #     derivation rather than a filter: take a het CNV, look for a het SNV in the
  #     same gene. CompoundHetDeriver already performs exactly that pairing —
  #     including CNV-to-SNV pairs — and stamps the result, so the pass reads the
  #     stamp. It therefore requires `rake variants:compound_het` to have been run;
  #     without it the column is null and the pass matches nothing, which is why
  #     the cascade's own comment says so rather than leaving it to be discovered.
  #   * The paper gives no size floor and none is imposed. ERDS and CNVnator have
  #     their own resolution limits and inventing a second one here would filter on
  #     a threshold no reader could find in the methods.
  module NewgsCnvCascade
    module_function

    # The internal-cohort ceiling, both callers, as published.
    INTERNAL_MAX = 0.1

    # Both frequency filters, which every pass shares. `lt_or_null` because a call
    # absent from the internal cohort is the rarest possible reading, and the
    # column is blank rather than zero for it — treating blank as "fails the
    # filter" would drop exactly the calls the pass is looking for.
    def internal_frequency
      [
        { "field" => "erds_internal_frequency", "op" => "lt_or_null", "value" => INTERNAL_MAX },
        { "field" => "cnvnator_internal_frequency", "op" => "lt_or_null", "value" => INTERNAL_MAX }
      ]
    end

    def in_a_gene
      { "field" => "gene_symbol", "op" => "present" }
    end

    def passes
      [
        {
          name: "newgs_cnv_exonic", version: 1, label: "Pass 1 — rare, exon-overlapping",
          description: "Published NeWGS CNV pass 1: rare in the lab's own sequenced " \
                       "parents by both callers, in a gene, and overlapping an exon.",
          definition: {
            "all" => internal_frequency + [
              in_a_gene,
              # An intronic deletion and one that removes coding sequence are
              # different findings. Pass 1 is about the second.
              { "field" => "exon_symbol", "op" => "present" }
            ]
          }
        },
        {
          name: "newgs_cnv_disease_gene", version: 2, label: "Pass 2 — rare, in a disease gene",
          description: "Published NeWGS CNV pass 2: rare in the lab's own sequenced parents " \
                       "by both callers, in a gene, and in OMIM's morbid map (the report's " \
                       "own OMIM_Morbid column).",
          definition: {
            "all" => internal_frequency + [
              in_a_gene,
              { "field" => "omim_morbid", "op" => "present" }
            ]
          }
        },
        {
          name: "newgs_cnv_second_hit", version: 1, label: "Pass 3 — second hit with an SNV",
          description: "Published NeWGS CNV pass 3: a heterozygous CNV whose gene also " \
                       "carries a heterozygous SNV. Requires the compound-het derivation " \
                       "to have run (rake variants:compound_het).",
          definition: {
            "all" => [
              in_a_gene,
              { "field" => "comp_het_status", "op" => "present" }
            ]
          }
        }
      ]
    end

    def upsert! = FilterTemplates.upsert!(passes)
  end
end
