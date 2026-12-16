class GenePanelMember < ApplicationRecord
  belongs_to :gene_panel

  validates :gene_symbol, presence: true,
                          uniqueness: { scope: :gene_panel_id }
end
