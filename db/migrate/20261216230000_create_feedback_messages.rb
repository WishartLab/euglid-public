# Messages sent with the Contact page's form (FeedbackMessage): kept so none is
# lost while mail is down or not yet configured, and deleted after the
# retention period by FeedbackCleanupJob.
class CreateFeedbackMessages < ActiveRecord::Migration[8.0]
  def change
    create_table :feedback_messages do |t|
      t.string :topic, null: false
      t.text :body, null: false
      t.string :name
      t.string :email
      t.references :user, type: :uuid, foreign_key: { on_delete: :nullify }
      t.datetime :emailed_at
      t.timestamps
    end
    add_index :feedback_messages, :created_at
  end
end
