module FilterTemplates
  # The default cascade with GIAB's own quality evidence added.
  #
  # GIAB's VCFs carry no GATK annotations — they are an arbitrated merge across
  # sequencing platforms rather than one caller's output, so there is no VQSLOD,
  # QD, MQ or FS to filter on, and FILTER is PASS for every record. The default
  # cascade therefore runs on GIAB with a QC gate that excludes nothing.
  #
  # What GIAB supplies instead is arguably stronger. Over 200,000 chr1 records:
  # `platforms >= 3` holds for 98.1% and means three independent sequencing
  # technologies agreed on the call; `difficultregion` flags the 22.1% sitting in
  # segmental duplications, tandem repeats or low-mappability sequence.
  #
  # **Derived from the default rather than copied.** The biology — which
  # consequences, which frequencies, which splice window — lives in one place, and
  # this template varies only the QC. Copying the passes would let the two drift
  # the first time either is edited.
  module GiabBenchmarkCascade
    module_function

    # Three agreeing platforms, and not in a region GIAB itself flags as hard.
    # `absent` rather than a `contains` exclusion list: difficultregion names
    # dozens of overlapping tracks and any of them is reason enough for caution
    # on a benchmark run.
    QC = [
      { "field" => "info.platforms", "op" => "gte", "value" => 3 },
      { "field" => "info.difficultregion", "op" => "absent" }
    ].freeze

    def passes
      RareDiseaseCascade.passes.map do |pass|
        pass.merge(
          name: pass[:name].sub("euglid_default", "giab_benchmark"),
          # Inherited, not fixed at 1. Deriving the definition from the default
          # while pinning the version would let a change to the default silently
          # rewrite what an already-published giab_benchmark v1 meant — the exact
          # thing definition_hash and versioning exist to prevent.
          version: pass[:version],
          label: "#{pass[:label]} (GIAB QC)",
          description: "#{pass[:description]} Adds GIAB's own call-confidence " \
                       "evidence: three or more agreeing platforms, outside the " \
                       "regions GIAB flags as difficult.",
          definition: { "all" => QC + [ pass[:definition] ] }
        )
      end
    end

    def upsert! = FilterTemplates.upsert!(passes)
  end
end
