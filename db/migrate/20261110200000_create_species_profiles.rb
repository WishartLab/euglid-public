# One species card per catalogue species name: Wikipedia's lead for it and, when
# its article's image is freely licensed on Wikimedia Commons, that image with
# its author and licence. Filled by `rake species:fetch_cards`; read by the
# taxonomy tree. The image (a 480 px thumbnail, tens of KB) is kept in the row,
# so the cards need no files outside the database.
class CreateSpeciesProfiles < ActiveRecord::Migration[8.0]
  def change
    create_table :species_profiles do |t|
      t.string :species, null: false
      t.string :status, null: false
      t.string :matched_name
      t.string :article_title
      t.string :article_url
      t.bigint :article_revision
      t.text :extract
      t.string :image_page_url
      t.string :image_author
      t.string :image_licence
      t.string :image_licence_url
      t.string :image_content_type
      t.integer :image_width
      t.integer :image_height
      t.string :image_sha256
      t.binary :image_data
      t.text :error
      t.datetime :fetched_at, null: false
      t.timestamps
    end
    add_index :species_profiles, :species, unique: true
    add_check_constraint :species_profiles, "status IN ('found', 'not_found', 'failed')",
                         name: "species_profiles_status_check"
  end
end
