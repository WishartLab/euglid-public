# Term lookup over the loaded Human Phenotype Ontology, for the picker a submitter
# uses to say what the patient has (F9/E3).
#
# Read-only over a public ontology, so it is not behind the job read guard — there
# is nothing here about anybody's data. What a submitter *chooses* is private and
# lives on their job; what exists to choose from is not.
class Api::HpoController < Api::BaseController
  LIMIT = 20
  MIN_QUERY = 2

  # GET /api/hpo/search?q=seizure
  #
  # Matches the term id, the name, or a synonym. Synonyms matter more than they
  # look: HPO's preferred label for what a clinician calls "infantile spasms" is
  # "Epileptic spasms", and a picker that only searched names would tell them the
  # term does not exist.
  def search
    query = params[:q].to_s.strip
    return render json: { terms: [] } if query.length < MIN_QUERY

    unless ReferenceTerm.where(ontology: PhenotypeMatch::ONTOLOGY).exists?
      return render json: {
        terms: [],
        # Not an empty result. "No HPO is loaded on this server" and "no term
        # matches what you typed" would look identical in the picker, and the
        # first one is an operator's problem the submitter cannot solve by typing
        # more carefully.
        unavailable: "No HPO ontology is loaded on this server."
      }
    end

    render json: { terms: matches(query).map { |term| term_json(term) } }
  end

  private

  def matches(query)
    scope = ReferenceTerm.where(ontology: PhenotypeMatch::ONTOLOGY)
    if query.match?(/\AHP:?\d*\z/i)
      return scope.where("term_id ILIKE ?", "#{query.upcase.sub(/\AHP:?/, 'HP:')}%")
                  .order(:term_id).limit(LIMIT)
    end

    like = "%#{ActiveRecord::Base.sanitize_sql_like(query)}%"
    scope.where("name ILIKE :like OR EXISTS (SELECT 1 FROM unnest(synonyms) s WHERE s ILIKE :like)",
                like: like)
         # Exact-prefix names first: someone typing "seizure" wants HP:0001250
         # Seizure, not the forty terms with "seizure" somewhere in the middle.
         .order(Arel.sql(ActiveRecord::Base.sanitize_sql_array(
           [ "(name ILIKE ?) DESC, length(name), name", "#{ActiveRecord::Base.sanitize_sql_like(query)}%" ]
         )))
         .limit(LIMIT)
  end

  def term_json(term)
    { term_id: term.term_id, name: term.name, definition: term.definition&.truncate(220) }
  end
end
