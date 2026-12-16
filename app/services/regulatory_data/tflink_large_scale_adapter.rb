module RegulatoryData
  # TFLink's large-scale files: TF → target pairs found only in genome-wide
  # binding experiments, nearly all ChIP-seq peaks collected by GTRD. A pair
  # with any small-scale evidence is in the small-scale file instead
  # (TflinkAdapter); rows marked so here are skipped, so the two never overlap.
  #
  # Binding near a gene does not show that the factor regulates it, and every
  # row cites the one study that reported the peak, so the publication count
  # says nothing about support. Every record is the low tier.
  class TflinkLargeScaleAdapter < TflinkAdapter
    SOURCE_DB = "tflink_ls".freeze

    def keeps_low_confidence?
      true
    end

    private

    def skip_row?(row, cols)
      column = cols["Small-scale.evidence"]
      column && row[column].to_s.strip.casecmp?("yes")
    end

    def infer_confidence(_pmids, _source_dbs)
      "low"
    end
  end
end
