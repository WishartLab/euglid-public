# Lipid species a species' metabolome lists but the species cannot make.
#
# Baker's yeast has no delta-12 or delta-15 fatty acid desaturase (it lacks
# FAD2 and FAD3), so its acyl chains are 16:0, 16:1, 18:0 and 18:1 (with short
# and very-long saturated ones). Its metabolome, imported from HMDB's enzyme
# links, also listed human lipid species such as DG(16:1/22:6), which the
# supervisor's 16 December 2026 test found. A species named here has every
# lipid species with an acyl chain of 16 or more carbons and two or more
# double bonds removed from its metabolome (rake metabolites:prune_unmade_lipids).
#
# A name may give the chains' total instead of each chain: PC(36:2) is
# dioleoyl-PC, two 18:1 chains, which yeast makes. Such a name counts only when
# it has more double bonds than chains, so that one chain must hold two.
class UnmadeLipids
  SPECIES = [ "Saccharomyces cerevisiae" ].freeze
  # A lipid's acyl chains in LIPID MAPS shorthand: "22:6(4Z,7Z,...)" in
  # "DG(16:1(9Z)/22:6(4Z,7Z,10Z,13Z,16Z,19Z)/0:0)".
  LIPID = /\A(?:DG|TG|MG|PC|PE|PS|PI|PG|PA|CL|CDP-DG|LysoPC|LysoPE|LysoPS|LysoPI|LysoPA|PIP\d?|CE|SM|Cer)\(/
  CHAIN = /(?<![\d.])(\d{1,2}):(\d{1,2})(?![\d])/
  MIN_CARBONS = 16
  MIN_DOUBLE_BONDS = 2
  # Fatty acyl chains by lipid class; every class not matched here has two.
  CHAINS_IN_CLASS = { /\A(?:MG|CE|Lyso)/ => 1, /\ATG/ => 3, /\ACL/ => 4 }.freeze

  def self.applies_to?(genome) = SPECIES.any? { |name| genome.species.to_s.start_with?(name) }

  # Whether a metabolite name is a lipid species with a polyunsaturated chain.
  def self.polyunsaturated?(name)
    name = name.to_s
    return false unless name.match?(LIPID)

    chains = name.scan(CHAIN).map { |pair| pair.map(&:to_i) }
    in_class = CHAINS_IN_CLASS.find { |pattern, _| name.match?(pattern) }&.last || 2
    return chains.first.last > in_class if chains.one? && in_class > 1

    chains.any? { |carbons, bonds| carbons >= MIN_CARBONS && bonds >= MIN_DOUBLE_BONDS }
  end

  # The genome's metabolome rows whose metabolite is such a lipid.
  def self.rows(genome)
    genome.metabolomes.includes(:metabolite).select { |row| polyunsaturated?(row.metabolite&.name) }
  end
end
