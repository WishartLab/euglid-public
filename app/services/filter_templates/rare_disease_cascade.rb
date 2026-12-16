module FilterTemplates
  # Euglid's shipped default filter cascade — a starting methodology so a researcher
  # begins from a published-style pass sequence rather than a blank form, exactly as a
  # rare-disease trio WGS study (e.g. the NeWGS neonatal-encephalopathy workflow this
  # pipeline was built against) layers a strict pass, a relaxed pass, and a splice/
  # synonymous pass over one annotated table.
  #
  # These thresholds and consequence vocabularies are DEFAULTS, versioned in code and
  # editable: a lab clones a set, adjusts, and re-runs. They are NOT a verbatim copy of
  # any one paper's exact cut-offs. Field names are the TCAG/ANNOVAR canonical names
  # (see AnnotationProfiles::TcagAnnovar); a native VCF run without those annotation
  # columns will report them as unavailable per pass rather than matching nothing.
  #
  # Each entry seeds a FilterSet (name+version). RareDiseaseCascade.upsert! returns them
  # ordered strict -> relaxed -> splice for the pass runner.
  module RareDiseaseCascade
    module_function

    # ANNOVAR typeseq (region) and effect (exonic function) vocabularies used below.
    CODING_SPLICE = %w[exonic splicing exonic;splicing].freeze
    SYNONYMOUS    = "synonymous SNV".freeze

    # Version 4: every pass requires the proband to carry the allele. Without it a
    # rare variant carried only by a parent was a candidate: on GIAB's RTG trio
    # (28 October) 1,812 of 4,436 candidates were alleles the proband does not
    # carry, among them the run's only pathogenic suggestion. Hemizygous counts,
    # for a male proband's X; a no-call does not.
    #
    # No allele-balance band here, unlike `newgs_snv` (version 5): a heterozygote
    # below 0.25 is as likely a post-zygotic mosaic de novo as an artefact, and the
    # default must not drop the first to remove the second. The proband's balance
    # is read on the evidence panel instead ("Is this the cause?", family point).
    PROBAND_CARRIES = { "field" => "zygosity", "op" => "in",
                        "value" => [ VariantCall::HET, VariantCall::HOM_ALT, VariantCall::HEMI ],
                        "sample" => "proband" }.freeze

    def passes
      [
        {
          name: "euglid_default_strict", version: 4, label: "Strict",
          description: "High-confidence, rare/novel, coding or splice, carried by the " \
                       "proband. The de novo / recessive candidate pass.",
          definition: {
            "all" => [
              PROBAND_CARRIES,
              { "field" => "filter_status",   "op" => "eq",         "value" => "PASS" },
              { "field" => "depth",           "op" => "gte",        "value" => 10, "sample" => "proband" },
              { "field" => "genotype_quality", "op" => "gte",        "value" => 20, "sample" => "proband" },
              { "field" => "gnomad_exome_all", "op" => "lt_or_null", "value" => 0.001 },
              { "field" => "gnomad_genome_all", "op" => "lt_or_null", "value" => 0.001 },
              { "any" => [
                { "field" => "typeseq", "op" => "eq", "value" => "splicing" },
                { "all" => [
                  { "field" => "typeseq", "op" => "in", "value" => %w[exonic exonic;splicing] },
                  { "field" => "effect", "op" => "not_in", "value" => [ SYNONYMOUS ] }
                ] }
              ] }
            ]
          }
        },
        {
          name: "euglid_default_relaxed", version: 4, label: "Relaxed",
          description: "Broader frequency and consequence — catches candidates the " \
                       "strict pass excludes, including synonymous coding.",
          definition: {
            "all" => [
              PROBAND_CARRIES,
              { "field" => "filter_status",   "op" => "eq",         "value" => "PASS" },
              { "field" => "depth",           "op" => "gte",        "value" => 8, "sample" => "proband" },
              { "field" => "gnomad_exome_all", "op" => "lt_or_null", "value" => 0.01 },
              { "field" => "gnomad_genome_all", "op" => "lt_or_null", "value" => 0.01 },
              { "field" => "typeseq",         "op" => "in",
                "value" => %w[exonic splicing exonic;splicing ncRNA_exonic ncRNA_splicing] }
            ]
          }
        },
        {
          name: "euglid_default_splice_synonymous", version: 4, label: "Splice / synonymous",
          description: "Synonymous or splice-region variants near a junction — the " \
                       "class routine coding filters miss.",
          # Version 4 also requires the caller's PASS, which this pass alone lacked:
          # two of the RTG trio's de novo candidates were calls the caller itself
          # failed. It still has no depth predicate, on purpose: a rare splice variant
          # below the other passes' proband depth is what only this pass can reach.
          definition: {
            "all" => [
              PROBAND_CARRIES,
              { "field" => "filter_status", "op" => "eq", "value" => "PASS" },
              { "any" => [
                { "all" => [
                  { "field" => "typeseq",           "op" => "eq",         "value" => "splicing" },
                  { "field" => "gnomad_exome_all",  "op" => "lt_or_null", "value" => 0.01 },
                  { "field" => "gnomad_genome_all", "op" => "lt_or_null", "value" => 0.01 }
                ] },
                { "all" => [
                  { "field" => "effect",                   "op" => "eq",         "value" => SYNONYMOUS },
                  { "field" => "distance_splice_junction", "op" => "lte",        "value" => 10 },
                  { "field" => "gnomad_exome_all",         "op" => "lt_or_null", "value" => 0.01 },
                  { "field" => "gnomad_genome_all",        "op" => "lt_or_null", "value" => 0.01 }
                ] }
              ] }
            ]
          }
        }
      ]
    end

    def upsert! = FilterTemplates.upsert!(passes)
  end
end
