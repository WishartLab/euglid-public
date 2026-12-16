# Requests for an other-eukaryote variant bundle on a genome that has none (C6).
# One row per genome, counted, so the most requested genomes are visible; only
# an administrator turns a request into a build.
class CreateVariantReferenceRequests < ActiveRecord::Migration[8.0]
  def change
    create_table :variant_reference_requests do |t|
      t.references :genome, null: false, foreign_key: true, index: { unique: true }
      t.string :status, null: false, default: "requested"
      t.integer :request_count, null: false, default: 1
      t.datetime :first_requested_at, null: false
      t.datetime :last_requested_at, null: false
      t.text :decision_note
      t.timestamps
    end
    add_check_constraint :variant_reference_requests,
                         "status IN ('requested', 'building', 'fulfilled', 'declined')",
                         name: "variant_reference_requests_status_check"
  end
end
