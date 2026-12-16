class ComparativeController < ApplicationController
  # DEPRECATED as a user feature: arbitrary reference-vs-reference comparison is no
  # longer surfaced in the EUGLID UI. Comparison now lives inside the FASTA
  # submission flow (upload vs its matched reference; see
  # Api::SubmissionsController + SubmissionResults.jsx). Retained for internal reuse.
  #
  # Top-level landing page for a precomputed comparative-genome result.
  # The bulk JSON is served separately by Api::ComparativeController; this
  # action only validates the pair, canonicalises ordering, and renders the
  # React mount point.
  ACCESSION_RE = /\A(GCF|GCA)_\d+\.\d+\z/

  # GET /compare/:pair_id  where pair_id = "ACC_A-ACC_B"
  def show
    a, b = (params[:pair_id] || "").split("-", 2)
    unless a && b && a.match?(ACCESSION_RE) && b.match?(ACCESSION_RE)
      render plain: "Invalid pair id", status: :bad_request
      return
    end

    # Canonicalise to lex-sorted order to match the bioservice's
    # cache_key_for(canonicalize_pair(...)). Redirecting (rather than
    # rendering with reversed order) keeps a single canonical URL per pair
    # and avoids two equivalent results pages competing in browser history.
    canon_a, canon_b = [a, b].sort
    if [canon_a, canon_b] != [a, b]
      redirect_to comparative_path(pair_id: "#{canon_a}-#{canon_b}"),
                  status: :moved_permanently
      return
    end

    @target_accession = canon_a
    @query_accession  = canon_b
    @pair_id          = "#{canon_a}-#{canon_b}"
    @target_genome    = Genome.find_by(accession_number: canon_a)
    @query_genome     = Genome.find_by(accession_number: canon_b)
  end
end
