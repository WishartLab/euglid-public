class Api::ComparativeController < Api::BaseController
  # DEPRECATED as a user feature: this serves the arbitrary accession-pair cache
  # for the standalone "Compare Genomes" tool, which is no longer surfaced in the
  # UI. Submission comparisons (upload vs matched reference) are served per-job by
  # Api::SubmissionsController instead. Retained for internal reuse.
  #
  # Public read-only endpoints for the precomputed comparative-genome JSON
  # cache produced by the bioservice (see euglid/bioservice/pipelines/comparative.py).
  # The cache files live on a shared volume the bioservice writes to and Rails
  # reads from — we never round-trip through HTTP for the bulk JSON.
  #
  # URL pair format: "ACC_A-ACC_B" (single dash, NCBI accessions never contain '-').
  # Bioservice cache filename: "{ACC_A}__vs__{ACC_B}.json" (double underscore +
  # 'vs' between the two lex-sorted accessions). HEAD is supported by Rails
  # automatically for any GET action.
  ACCESSION_RE = /\A(GCF|GCA)_\d+\.\d+\z/

  # GET /api/comparative/:pair_id
  def show
    json_path = resolve_cache_path(params[:pair_id], suffix: ".json")
    return head :not_found unless json_path && File.exist?(json_path)

    send_file json_path, type: "application/json", disposition: "inline"
  end

  # GET /api/comparative/:pair_id/metadata
  def metadata
    meta_path = resolve_cache_path(params[:pair_id], suffix: ".metadata.json")
    return head :not_found unless meta_path && File.exist?(meta_path)

    send_file meta_path, type: "application/json", disposition: "inline"
  end

  private

  # Directory holding the precomputed cgview-comparative-v1 JSONs. Honors
  # `COMPARATIVE_JSON_DIR` so the same env var configures both services.
  # Defaults match the bioservice's `settings.data_dir / "comparative_json"`
  # — that resolves to `<RAILS_ROOT>/data/comparative_json/` because
  # `settings.data_dir` is `_RAILS_ROOT / "data"` (euglid/data/, NOT
  # bioservice/data/). See bioservice/config.py.
  def comparative_json_dir
    ENV["COMPARATIVE_JSON_DIR"].presence ||
      Rails.root.join("data", "comparative_json").to_s
  end

  # Parse "ACC_A-ACC_B", validate both halves, return the full path to the
  # corresponding cache file. Lex-sorts the pair to match the bioservice's
  # `cache_key_for(canonicalize_pair(...))` so a request with reversed
  # accessions still finds the JSON. Returns nil for any malformed input.
  def resolve_cache_path(pair_id, suffix:)
    return nil if pair_id.blank?

    a, b = pair_id.split("-", 2)
    return nil unless a && b
    return nil unless a.match?(ACCESSION_RE) && b.match?(ACCESSION_RE)

    canon_a, canon_b = [a, b].sort
    File.join(comparative_json_dir.to_s, "#{canon_a}__vs__#{canon_b}#{suffix}")
  end
end
