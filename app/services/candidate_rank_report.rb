# Where a known causal variant sits in a run's candidate list.
#
# The measurement the phenotype tools are compared on: given a solved case, is
# the causal variant first, in the first five, in the first ten (Jacobsen et al.
# 2022; Ghasemnejad et al. 2026)? `rake variants:rank_report` runs it over one
# run or a table of them.
#
# The list is the one the results page shows, the cascade's candidates, read in
# each order the run offers (CandidateRanking). The position is the row a
# reviewer would find the variant on, so two variants Exomiser ranks equally do
# not both count as first. A causal variant the cascade did not surface has no
# position, and is reported as missed rather than left out: a filter that drops
# the answer is the failure this exists to see.
class CandidateRankReport
  ORDERS = [ CandidateRanking::EXOMISER, CandidateRanking::EVIDENCE ].freeze
  TOP = [ 1, 5, 10 ].freeze
  VARIANT = /\A(?<chrom>[^:\s]+)[:\-](?<pos>[\d,]+)[:\-](?<ref>[ACGTN]+)[:>\-](?<alt>[ACGTN]+|<[^>]+>)\z/i

  class Error < StandardError; end

  Case = Data.define(:label, :run_id, :variant, :allele_id, :candidates, :positions, :exomiser_rank) do
    def missed? = positions.values.all?(&:nil?)
  end

  # "chr20:63413555:C:T" (or 20-63413555-C-T, chr20:63413555:C>T) in `run`.
  def self.allele_in(run, variant)
    match = VARIANT.match(variant.to_s.strip) or raise Error, "not a variant like chr20:63413555:C:T: #{variant.inspect}"
    accession = Grch38Contigs.accession_for(match[:chrom]) or raise Error, "unrecognized contig in #{variant}"
    run.alleles.find_by(chromosome_accession: accession, pos: match[:pos].delete(",").to_i,
                        ref: match[:ref].upcase, alt: match[:alt].start_with?("<") ? match[:alt] : match[:alt].upcase)
  end

  def initialize(run)
    @run = run
  end

  def locate(variant, label: nil)
    allele = self.class.allele_in(@run, variant)
    raise Error, "run #{@run.id} has no allele #{variant}" unless allele

    Case.new(
      label: label.presence || variant, run_id: @run.id, variant: variant, allele_id: allele.id,
      candidates: candidates.count,
      positions: orders.index_with { |order| ordered(order).index(allele.id)&.+(1) },
      exomiser_rank: Integer(RunPayloads.fetch(@run, [ allele.id ], source_key: AlleleAnnotation::NATIVE_SOURCE)
                                        .dig(allele.id, CandidateRanking::EXOMISER_KEY), exception: false)
    )
  end

  # The orders this run can be read in, of the two compared.
  def orders = ORDERS & CandidateRanking.available(@run)

  # { order => { 1 => n, 5 => n, 10 => n, "missed" => n, "cases" => n } } over cases.
  def self.summary(cases)
    ORDERS.each_with_object({}) do |order, out|
      scored = cases.select { |item| item.positions.key?(order) }
      next if scored.empty?

      out[order] = TOP.to_h { |k| [ k, scored.count { |item| item.positions[order]&.<=(k) } ] }
                      .merge("missed" => scored.count { |item| item.positions[order].nil? }, "cases" => scored.size)
    end
  end

  private

  def candidates = @run.run_variants.surfaced

  def ordered(order)
    (@ordered ||= {})[order] ||= CandidateRanking.apply(candidates, @run, order).pluck(:allele_id)
  end
end
