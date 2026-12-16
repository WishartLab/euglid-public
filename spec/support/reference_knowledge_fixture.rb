# Loads spec/fixtures/reference_knowledge/gene_evidence.json into the reference
# tables.
#
# A slice of the real loaded knowledge — ATP13A2, PLEKHG5, HSPG2, CLCNKA,
# PPARGC1B — recorded by `rake annotations:refresh_knowledge_fixture`. Those are
# the genes the annotation-seam fixture's loci actually land in, so the E2E can
# exercise the gene-evidence join and the ACMG suggester on real curations rather
# than on rows invented to satisfy the code.
#
# Regenerate with:
#   RAILS_ENV=... bundle exec rake annotations:refresh_knowledge_fixture
module ReferenceKnowledgeFixture
  PATH = Rails.root.join("spec/fixtures/reference_knowledge/gene_evidence.json")

  module_function

  def data = @data ||= JSON.parse(PATH.read)

  def load!
    now = Time.current
    ReferenceEvidenceRecord.insert_all(
      data["evidence"].map { |row| row.merge("created_at" => now, "updated_at" => now) },
      unique_by: "idx_reference_evidence_source_key"
    )
    ReferenceTerm.insert_all(
      data["terms"].map { |row| row.merge("created_at" => now, "updated_at" => now) },
      unique_by: %i[ontology term_id]
    )
  end

  def genes = data["genes"]
end
