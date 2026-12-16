# A saved selection used to be a background rebuild of the whole result (hours on a
# catalogue VCF). Results now carry Parquet tables and a selection is a filter the
# bioservice applies per request, so every saved selection is usable at once. The
# one piece of work left is the filtered VCF download, which is prepared on request
# and tracked here. `manifest_path` stays for selections built the old way.
class AddExportsToEukaryoteVariantSelections < ActiveRecord::Migration[8.0]
  def up
    add_column :eukaryote_variant_selections, :export_status, :string, default: "none", null: false
    add_column :eukaryote_variant_selections, :export_path, :string
    add_column :eukaryote_variant_selections, :export_error, :text
    add_check_constraint :eukaryote_variant_selections,
                         "export_status IN ('none', 'queued', 'running', 'completed', 'failed')",
                         name: "eukaryote_selection_export_status"
    change_column_default :eukaryote_variant_selections, :status, from: "queued", to: "completed"
    execute "UPDATE eukaryote_variant_selections SET status = 'completed', error_message = NULL WHERE status <> 'completed'"
  end

  def down
    change_column_default :eukaryote_variant_selections, :status, from: "completed", to: "queued"
    remove_check_constraint :eukaryote_variant_selections, name: "eukaryote_selection_export_status"
    remove_column :eukaryote_variant_selections, :export_error
    remove_column :eukaryote_variant_selections, :export_path
    remove_column :eukaryote_variant_selections, :export_status
  end
end
