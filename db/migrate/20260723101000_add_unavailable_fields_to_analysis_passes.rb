# When a pass references a field (or sample role) the run doesn't carry, it is not
# evaluated — variant_count stays NULL and this records what was missing, so the UI can
# say "this pass needs VQSLOD, which this run lacks" instead of showing a misleading 0.
class AddUnavailableFieldsToAnalysisPasses < ActiveRecord::Migration[8.0]
  def change
    add_column :analysis_passes, :unavailable_fields, :string, array: true, default: [], null: false
  end
end
