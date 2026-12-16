# Links inferred from co-expression (the pea atlas) carry no publications, so
# they cannot sit on the publication-count tiers; they get a tier of their own.
class AddInferredGeneInteractionConfidence < ActiveRecord::Migration[8.0]
  def up
    add_enum_value :gene_interaction_confidence, "inferred", if_not_exists: true
  end

  def down
    raise ActiveRecord::IrreversibleMigration, "PostgreSQL cannot drop an enum value"
  end
end
