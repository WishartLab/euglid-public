# Finds the second hit.
#
# Autosomal recessive disease needs both copies of a gene broken. One mechanism
# is a homozygous variant, which InheritanceDeriver already labels. The other is
# two *different* variants, one on each copy — compound heterozygosity — and it
# is invisible to every filter the cascade runs, because each variant on its own
# looks like an ordinary rare het. Nothing in a per-variant predicate can see
# that a second one sits 4 kb away in the same gene.
#
# **Trans is the entire question.** Two rare hets in one gene are on opposite
# copies about half the time. A cis pair leaves one intact copy of the gene and
# explains nothing, so a tool that reports both cases identically has told the
# reviewer nothing they can act on. Three routes establish trans here, and each
# variant records which one it got:
#
#   trans_confirmed  one variant maternal, the other paternal. Requires a trio
#                    and requires InheritanceDeriver to have pinned the parent
#                    of origin, which it only does when the *other* parent is a
#                    confident hom-ref.
#   trans_phased     both variants in one read-backed phase set, on opposite
#                    haplotypes (0|1 against 1|0). Needs no pedigree at all, so
#                    it is the route that works for a singleton. On the GIAB
#                    reference trio 98% of calls carry a phase set.
#   unphased         two rare hets in one gene and no way to separate them. A
#                    candidate worth a look, explicitly not a finding.
#
# **Why a frequency ceiling.** Pairing every het in a gene is useless: a typical
# gene carries dozens of common heterozygous variants and every one of them
# would pair with every other. The ceiling scopes the search to alleles rare
# enough to plausibly be disease-causing, which is what makes the output a
# shortlist rather than a combinatorial explosion. It is a parameter, not a
# constant, and it is recorded in the receipt.
class CompoundHetDeriver
  DEFAULT_MAX_AF = 0.01

  TRANS_CONFIRMED = "trans_confirmed".freeze
  TRANS_PHASED    = "trans_phased".freeze
  UNPHASED        = "unphased".freeze

  PARENTAL = { RunVariant::MATERNAL => :mother, RunVariant::PATERNAL => :father }.freeze

  # **A partner has to be able to break the gene.** Sharing a gene symbol does not
  # say that. For an *intergenic* variant ANNOVAR reports the symbol of the
  # nearest gene, not one the variant lies in, so pairing on the symbol alone put
  # 196 variants that are not in the gene at all into groups on the first real
  # run — and intronic partners outnumbered coding ones 36 to 1, burying 132 real
  # candidates in 3,428.
  #
  # Components, not whole strings: ANNOVAR writes compound values like
  # `exonic;splicing` and `UTR5;UTR3`, which must qualify, and `upstream;downstream`,
  # which must not.
  PARTNER_CONSEQUENCES = %w[exonic splicing ncRNA_exonic UTR3 UTR5].freeze

  # A copy-number call is exempt: it has no consequence annotation at all, because
  # the consequence engine skips symbolic ALTs. Whether it disrupts the gene is
  # decided by the CNV evidence — the dosage maps and cnv_coding_exon_overlap —
  # not here.
  CONSEQUENCE_FIELD = "typeseq".freeze

  Candidate = Struct.new(:run_variant_id, :gene, :inheritance, :phase_set, :genotype)

  # A variant can belong to more than one gene's group, and with copy-number calls
  # that is routine rather than an edge case: a 2 Mb deletion is in a group for
  # every gene under it. `comp_het_group` is one column, so one group has to win,
  # and it should be the best-evidenced one — not whichever the hash happened to
  # stamp last, which is what an update-as-you-go loop gives.
  STATUS_RANK = { UNPHASED => 0, TRANS_PHASED => 1, TRANS_CONFIRMED => 2 }.freeze

  def initialize(run, max_af: DEFAULT_MAX_AF, restrict_partners: nil)
    @run = run
    @max_af = max_af
    @restrict_partners = restrict_partners
  end

  # False when the run carries no consequence annotation, in which case the
  # restriction cannot be applied and is not pretended: pairing falls back to gene
  # symbol alone and the caller is told, rather than an empty result that reads as
  # "no compound hets" when it means "nothing said which variants are in a gene".
  def restricted?
    return @restrict_partners unless @restrict_partners.nil?

    @restricted = @run.available_fields.to_a.include?(CONSEQUENCE_FIELD) if @restricted.nil?
    @restricted
  end

  # Returns a {status => count} tally of what was written.
  def derive!
    proband = @run.samples.proband.first
    return {} unless proband

    reset!
    assignments = {}

    candidates_for(proband).group_by(&:gene).each do |gene, members|
      next if members.size < 2

      status = classify(members)
      next unless status

      rank = STATUS_RANK.fetch(status)
      members.each do |member|
        held = assignments[member.run_variant_id]
        # Stronger evidence wins; the gene name breaks a tie, so the result does
        # not depend on hash iteration order.
        next if held && (held.first > rank || (held.first == rank && held[1] <= gene))

        assignments[member.run_variant_id] = [ rank, gene, status ]
      end
    end

    stamp!(prune_singletons(assignments))
  end

  private

  # Re-running must not leave the previous derivation's labels on rows that no
  # longer qualify, the same reason PassRunner resets first_pass_ordinal.
  def reset!
    RunVariant.where(analysis_run_id: @run.id)
              .where.not(comp_het_group: nil)
              .update_all(comp_het_group: nil, comp_het_status: nil)
  end

  # The strongest route any pair in the group supports. A gene with three rare
  # hets where two are provably trans is a trans finding, not an unphased one.
  def classify(members)
    return TRANS_CONFIRMED if parental_trans?(members)
    return TRANS_PHASED if read_backed_trans?(members)

    UNPHASED
  end

  def parental_trans?(members)
    origins = members.filter_map { |m| PARENTAL[m.inheritance] }.uniq
    origins.size == 2
  end

  # Two variants in the same phase set, on opposite haplotypes. A phase set only
  # relates variants *within* it, so variants carrying different phase sets — or
  # none — say nothing about each other and are not compared.
  def read_backed_trans?(members)
    members.group_by(&:phase_set).any? do |phase_set, phased|
      next false if phase_set.blank? || phased.size < 2

      phased.filter_map { |m| haplotype(m.genotype) }.uniq.size == 2
    end
  end

  # Which copy carries the alt, for a phased genotype. Returns nil for anything
  # unphased ("0/1") or homozygous — neither locates the allele on a haplotype.
  def haplotype(genotype)
    return nil unless genotype.to_s.include?("|")

    alleles = genotype.split("|")
    return nil unless alleles.size == 2

    carries = alleles.each_index.select { |i| alleles[i] != "0" && alleles[i] != "." }
    carries.size == 1 ? carries.first : nil
  end

  # A variant belongs to a group for every gene it touches, but `comp_het_group`
  # holds one, so the loop above moves it to its best-evidenced gene. That can
  # empty out the gene it left: A = {v1, v2} and B = {v1, v3}, v1 goes to B, and
  # A is stamped on v2 alone. A group of one is not a compound het — the pairing
  # that justified it is in another group now — and 12 of the 59 groups on the
  # first real run were exactly that.
  #
  # One pass is enough. Dropping a variant unassigns it rather than moving it, so
  # no other group shrinks as a consequence.
  def prune_singletons(assignments)
    sizes = assignments.each_value.map { |(_, gene, _)| gene }.tally
    assignments.reject { |_, (_, gene, _)| sizes[gene] < 2 }
  end

  # One write per (gene, status) after every group has been considered, rather
  # than a write per group as it is found. That is what makes the tally exact: a
  # variant stamped into two groups and then overwritten used to be counted twice.
  def stamp!(assignments)
    tally = Hash.new(0)

    assignments.group_by { |_, (_, gene, status)| [ gene, status ] }
               .each do |(gene, status), entries|
      ids = entries.map(&:first)
      ids.each_slice(1_000) do |slice|
        RunVariant.where(id: slice).update_all(comp_het_group: gene, comp_het_status: status)
      end
      tally[status] += ids.size
    end
    tally
  end

  # Proband hets in a named gene, rare enough to be worth pairing, restricted to
  # genes carrying at least two of them. The count is a window function so the
  # table is read once rather than once to find the genes and again to fetch
  # their members.
  #
  # One row per (variant, gene), not per variant. A copy-number call has no
  # `gene_symbol` — the consequence engine skips symbolic ALTs — and carries the
  # genes it overlaps under `cnv_gene_symbols` instead, up to 200 of them. The
  # LATERAL unnest over both keys is what lets a het deletion of one copy pair
  # with a het SNV on the other, which is the whole reason a CNV belongs in this
  # search. concat_ws skips a null side, so an SNV yields exactly its one symbol.
  #
  # A spanning deletion (`*`) is excluded: it is the upstream deletion seen a
  # second time, and pairing the two reports one event as two hits in trans, the
  # opposite of what compound heterozygosity means. Expressed as a bind rather
  # than a SQL comment because this heredoc is squished onto a single line, where
  # a `--` comment swallows everything after it.
  #
  # The third frequency test is not decoration. A CNV has neither gnomAD key, so
  # both COALESCE to zero and it clears a rarity ceiling it was never measured
  # against — every common polymorphic deletion in the genome would pair with
  # every rare SNV under it.
  def candidates_for(proband)
    sql = <<~SQL.squish
      SELECT run_variant_id, gene, inheritance, phase_set, genotype FROM (
        SELECT rv.id AS run_variant_id,
               rv.inheritance,
               #{phase_set_expression},
               vc.genotype,
               g.gene,
               count(*) OVER (PARTITION BY g.gene) AS in_gene
        FROM run_variants rv
        JOIN variant_calls vc
          ON vc.allele_id = rv.allele_id
         AND vc.analysis_run_id = rv.analysis_run_id
         AND vc.sample_id = :proband_id
        JOIN alleles a ON a.id = rv.allele_id
        LEFT JOIN allele_annotations aa
          ON aa.allele_id = rv.allele_id
         AND aa.analysis_run_id = rv.analysis_run_id
         AND aa.source_key = :source_key
        #{base_join}
        CROSS JOIN LATERAL unnest(string_to_array(
          concat_ws(';', #{field('gene_symbol')}, #{field('cnv_gene_symbols')}), ';'
        )) AS g(gene)
        WHERE rv.analysis_run_id = :run_id
          AND (#{annotated})
          AND vc.zygosity = :het
          AND g.gene <> ''
          AND a.variant_class <> :spanning
          AND COALESCE(#{field('gnomad_exome_all')}::numeric, 0) <= :max_af
          AND COALESCE(#{field('gnomad_genome_all')}::numeric, 0) <= :max_af
          AND COALESCE(#{field('cnv_population_frequency')}::numeric, 0) <= :max_af
          #{partner_clause}
      ) candidates
      WHERE in_gene >= 2
    SQL

    binds = { proband_id: proband.id, run_id: @run.id, het: VariantCall::HET,
              source_key: source_key, max_af: @max_af, spanning: Allele::SPANNING,
              **RunPayloads.base_binds(@run) }
    ActiveRecord::Base.connection.select_all(
      ApplicationRecord.sanitize_sql_array([ sql, binds ])
    ).map { |r| Candidate.new(*r.values_at("run_variant_id", "gene", "inheritance",
                                           "phase_set", "genotype")) }
  end

  # Empty when the run has no consequence annotation, so the SQL is the old query
  # verbatim rather than one that silently excludes everything.
  def partner_clause
    return "" unless restricted?

    list = PARTNER_CONSEQUENCES.map { |c| ActiveRecord::Base.connection.quote(c) }.join(", ")
    "AND (#{field('cnv_kind')} IS NOT NULL OR string_to_array(" \
      "#{field(CONSEQUENCE_FIELD)}, ';'" \
      ") && ARRAY[#{list}]::text[])"
  end

  BASE_ALIAS = "aab".freeze

  # The annotation is the run's own row and, for a run annotated in reference
  # mode, the shared cache row under it (RunPayloads). Both LEFT, so the inner
  # join that used to require an annotation is now this.
  def base_join = based? ? RunPayloads.base_join_template(BASE_ALIAS, "rv.allele_id") : ""

  def based? = RunPayloads.base_snapshot(@run).present?

  def annotated = based? ? "aa.allele_id IS NOT NULL OR #{BASE_ALIAS}.allele_id IS NOT NULL" : "aa.allele_id IS NOT NULL"

  def field(key)
    RunPayloads.field_sql("aa", (BASE_ALIAS if based?), ActiveRecord::Base.connection.quote(key))
  end

  # VCF 4.3: "All phased genotypes that do not contain a PS subfield are assumed
  # to belong to the same phased set." Requiring a literal PS therefore threw away
  # real phasing — GIAB's benchmarks are haplotype-resolved and write `0|1` / `1|0`
  # with no PS at all, so every one of run 4's 29,337 calls was phased and none
  # could be compared. `trans_phased` is documented above as the route that works
  # for a singleton, and it was unreachable for exactly the files it was for.
  #
  # Per contig, not globally, because that is the one thing the spec's "same
  # phased set" cannot mean: no caller phases across a chromosome boundary. A real
  # PS still wins where one is present.
  #
  # Unphased genotypes get NULL and are never compared, which is what
  # `read_backed_trans?` already required of a blank phase set.
  def phase_set_expression
    "CASE WHEN vc.phased THEN COALESCE(vc.phase_set, 'contig:' || a.chromosome_accession) " \
      "END AS phase_set"
  end

  def source_key
    if @run.annotation_provider == AnalysisRun::PROVIDER_NATIVE
      AlleleAnnotation::NATIVE_SOURCE
    else
      @run.annotation_profile&.key
    end
  end
end
