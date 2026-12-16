module FilterTemplates
  # The copy-number cascade — the CNV counterpart to RareDiseaseCascade, and the
  # first thing in this pipeline that filters on the structural catalogs.
  #
  # These thresholds are DEFAULTS, versioned in code and editable, exactly as the
  # SNV cascade's are. They are not a verbatim copy of any one lab's SOP. What is
  # not a default is the *shape*: three passes that ask three different questions,
  # because a CNV becomes a candidate by three unrelated routes and collapsing
  # them into one predicate loses two of them.
  #
  # **Every field here comes from the `structural` source.** A run annotated
  # without the CNV catalogs reports NOT EVALUATED on all three passes rather than
  # a count, which is the honest answer — "no CNV candidates" and "we never looked
  # at the CNV catalogs" must not read the same.
  #
  # `cnv_kind present` is how a pass selects copy-number calls. Only a locus that
  # is a dosage class (DEL/DUP/CNV) *and* large enough for the reference catalogs
  # to resolve gets any `cnv_*` payload at all, so its presence is exactly the
  # question "is this a CNV worth asking the catalogs about". On an SNV-only VCF
  # every pass evaluates and returns zero, which is correct and different from
  # unevaluable.
  module CnvCascade
    module_function

    # jsonb `->>` renders a JSON boolean as the text "true"/"false", so a boolean
    # payload key is compared as a string. Spelled out here rather than left as a
    # bare `true` in each definition, which would be quoted by the adapter and
    # only look correct.
    TRUE = "true".freeze

    LOSSES = %w[loss both].freeze
    GAINS  = %w[gain both].freeze

    SUFFICIENT_HI = "Sufficient Evidence for Haploinsufficiency".freeze
    SUFFICIENT_TS = "Sufficient Evidence for Triplosensitivity".freeze

    # ClinVar's own strings. Matched exactly rather than by substring: "Likely
    # pathogenic" and "Pathogenic" are different weights, and a `contains` test
    # would also fire on "Conflicting classifications of pathogenicity".
    PATHOGENIC = [ "Pathogenic", "Likely pathogenic", "Pathogenic/Likely pathogenic" ].freeze

    # ClinGen section 3's first band. A CNV covering this many protein-coding
    # genes scores on gene count alone, before anything is known about them.
    GENE_RICH = 25

    # Version 2: a call the proband is reference for is not a candidate. On GIAB's
    # Han trio (29 October) 90 of the 414 calls this cascade surfaced were the
    # parents' alone. Looser than the sequence cascade's rule on purpose: a
    # copy-number caller often writes no genotype or a partial one, and those calls
    # are kept; only a call of the proband as reference is not.
    PROBAND_NOT_REFERENCE = {
      "any" => [
        { "field" => "zygosity", "op" => "not_in", "value" => [ VariantCall::HOM_REF ], "sample" => "proband" },
        { "field" => "zygosity", "op" => "absent", "sample" => "proband" }
      ]
    }.freeze

    # Version 2: dosage evidence needs the call to touch coding sequence. ClinGen
    # section 2 scores a loss on haploinsufficiency when it removes the gene or its
    # coding sequence, and sends a call with both breakpoints in one gene to
    # sequence-variant interpretation (2E); an intronic deletion has no dosage
    # effect. Read as "overlaps the gene's region", 399 of the Han trio's deletions,
    # most a few hundred bases inside introns, were known dosage-sensitive.
    CODING = { "field" => "cnv_coding_exon_overlap", "op" => "eq", "value" => TRUE }.freeze

    def passes
      [
        {
          name: "euglid_cnv_rare_genic", version: 2, label: "Rare, gene-affecting",
          description: "Rare in healthy cohorts and removing or duplicating coding " \
                       "sequence. The primary CNV candidate pass.",
          definition: {
            "all" => [
              { "field" => "cnv_kind", "op" => "present" },
              PROBAND_NOT_REFERENCE,
              # The maximum any healthy or unselected cohort reports — gnomAD-SV,
              # gnomAD exome CNV, DGV, DECIPHER's population track. The maximum
              # rather than a mean, because the useful reading of cohorts that
              # disagree is "the most common any of them thinks this is".
              { "field" => "cnv_population_frequency", "op" => "lt_or_null", "value" => 0.01 },
              # DGV's gold standard is a curated merge across studies, not one
              # study's calls. A match there is a much stronger benign statement
              # than the rollup can express, so it excludes on its own.
              { "field" => "cnv_benign_gold_standard", "op" => "absent" },
              # An intronic deletion and one that removes an exon are different
              # findings. This pass is about the second.
              { "field" => "cnv_coding_exon_overlap", "op" => "eq", "value" => TRUE }
            ]
          }
        },
        {
          name: "euglid_cnv_known_dosage", version: 2, label: "Known dosage-sensitive",
          description: "Matches a pathogenic ClinVar structural variant, an established " \
                       "ClinGen dosage-sensitive region, or a recurrent CNV region.",
          # Deliberately carries no frequency cut-off. A recurrent CNV region is a
          # candidate because it is that region, and several — 15q11.2, 16p13.11 —
          # are common enough in population cohorts to be filtered out by a rarity
          # threshold that is correct for every other class of finding.
          definition: {
            "all" => [
              { "field" => "cnv_kind", "op" => "present" },
              PROBAND_NOT_REFERENCE,
              { "any" => [
                # A pathogenic ClinVar structural variant is matched at 50%
                # reciprocal overlap, so it is the same event, coding or not.
                { "field" => "cnv_clinvar_significance", "op" => "in", "value" => PATHOGENIC },
                # Dosage evidence is direction-specific: a deletion is scored on
                # haploinsufficiency and a duplication on triplosensitivity.
                # Applying either to both is how a duplication of a
                # haploinsufficient gene becomes a false positive.
                { "all" => [
                  { "field" => "cnv_kind", "op" => "in", "value" => LOSSES },
                  { "field" => "cnv_clingen_haploinsufficiency", "op" => "eq",
                    "value" => SUFFICIENT_HI },
                  CODING
                ] },
                { "all" => [
                  { "field" => "cnv_kind", "op" => "in", "value" => GAINS },
                  { "field" => "cnv_clingen_triplosensitivity", "op" => "eq",
                    "value" => SUFFICIENT_TS },
                  CODING
                ] },
                { "all" => [
                  { "field" => "cnv_clingen_recurrent_regions", "op" => "present" },
                  CODING
                ] }
              ] }
            ]
          }
        },
        {
          name: "euglid_cnv_large_or_gene_rich", version: 2, label: "Large or gene-rich",
          description: "Rare and either over 1 Mb or covering 25+ protein-coding genes — " \
                       "candidates on extent alone, before anything is known about the genes.",
          definition: {
            "all" => [
              { "field" => "cnv_kind", "op" => "present" },
              PROBAND_NOT_REFERENCE,
              { "field" => "cnv_population_frequency", "op" => "lt_or_null", "value" => 0.01 },
              { "any" => [
                { "field" => "cnv_length", "op" => "gte", "value" => 1_000_000 },
                { "field" => "cnv_gene_count", "op" => "gte", "value" => GENE_RICH }
              ] }
            ]
          }
        }
      ]
    end

    def upsert! = FilterTemplates.upsert!(passes)
  end
end
