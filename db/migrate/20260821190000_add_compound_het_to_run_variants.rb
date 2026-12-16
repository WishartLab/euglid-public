# Compound heterozygosity, recorded beside the inheritance label rather than on
# top of it.
#
# `inheritance` holds one string, so writing "comp_het" into it would destroy the
# maternal/paternal call — which for a compound het is the single most valuable
# thing known about the variant, because parent-of-origin is *how* trans was
# established. The two facts are orthogonal: a variant is inherited from one
# parent AND is one half of a biallelic pair. Two columns say both.
#
#   comp_het_group   the gene the pair sits in — the grouping key a reviewer
#                    needs to see the partners together
#   comp_het_status  how trans was established, which is what separates a
#                    finding from a guess:
#
#     trans_confirmed  one variant maternal, the other paternal
#     trans_phased     same read-backed phase set, opposite haplotypes — proves
#                      trans with no pedigree at all, so it works for singletons
#     unphased         two rare hets in one gene and nothing to phase them; a
#                      candidate to look at, not a finding
#
# The distinction is the whole point. Two rare hets in a gene are cis about half
# the time, and a cis pair leaves one intact copy and is not a recessive
# explanation for anything. Reporting the two states under one label would make
# the honest half of the output indistinguishable from the guessed half.
class AddCompoundHetToRunVariants < ActiveRecord::Migration[8.0]
  def change
    add_column :run_variants, :comp_het_group, :string
    add_column :run_variants, :comp_het_status, :string

    add_index :run_variants, %i[analysis_run_id comp_het_group],
              where: "comp_het_group IS NOT NULL",
              name: "index_run_variants_on_comp_het_group"
  end
end
