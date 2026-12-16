class Api::Internal::GenomesController < Api::Internal::BaseController
  LINEAGE_RANKS = %w[species genus family order class phylum kingdom].freeze

  # GET /api/internal/genomes/references
  def references
    after_id = Integer(params.fetch(:after_id, "0"), 10)
    per_page = Integer(params.fetch(:per_page, "500"), 10)
    return render(json: { error: "invalid_pagination" }, status: :bad_request) unless after_id >= 0 && per_page.between?(1, 500)

    scope = Genome.where(status: "complete").where.not(sourmash_signature_path: [ nil, "" ])
    # Fix the upper ID on the first page so newly inserted references cannot
    # extend a running scan. Keyset pagination avoids offset shifts.
    through_id = params.key?(:through_id) ? Integer(params[:through_id], 10) : (scope.maximum(:id) || 0)
    return render(json: { error: "invalid_pagination" }, status: :bad_request) if through_id < after_id

    scope = scope.where("id <= ?", through_id)
    total = scope.count
    # Include display metadata so confirmation does not need one lookup per
    # candidate after the catalogue has been read.
    rows = scope.where("id > ?", after_id).order(:id).limit(per_page + 1).pluck(
      :accession_number, :sequence_length, :sourmash_signature_path,
      :adenine_count, :cytosine_count, :thymine_count, :guanine_count,
      :genome_name, :common_name, :id, :proteome_signature_path,
      :species, :genus, :family, :order_name, :class_name, :phylum, :kingdom
    )
    more = rows.length > per_page
    genomes = rows.first(per_page).map do |row|
      {
        accession_number: row[0],
        sequence_length: row[1],
        sourmash_signature_path: row[2],
        adenine_count: row[3],
        cytosine_count: row[4],
        thymine_count: row[5],
        guanine_count: row[6],
        genome_name: row[7],
        common_name: row[8],
        proteome_signature_path: row[10],
        # The protein tier says which rank an upload likely shares with a
        # reference by comparing it with that reference's own relatives.
        lineage: LINEAGE_RANKS.zip(row[11..17]).to_h
      }
    end

    render json: {
      genomes: genomes, total: total, through_id: through_id,
      next_after_id: more ? rows[per_page - 1][9] : nil
    }
  rescue ArgumentError, TypeError
    render json: { error: "invalid_pagination" }, status: :bad_request
  end

  # GET /api/internal/genomes/:accession
  def show
    g = Genome.find_by(accession_number: params[:accession])
    return render json: { error: "not_found" }, status: :not_found unless g

    render json: {
      accession_number: g.accession_number,
      genome_name: g.genome_name,
      common_name: g.common_name,
      sequence_length: g.sequence_length,
      sourmash_signature_path: g.sourmash_signature_path,
      cgview_json_path: g.cgview_json_path,
      similarity_tsv_path: g.similarity_tsv_path,
      kingdom: g.kingdom,
      species: g.species
    }
  end

  # POST /api/internal/genomes/nearest_actg
  # Body: { sequence_length, adenine_count, cytosine_count, thymine_count, guanine_count }
  # Returns reference accessions whose ACTG counts are within ±10% of the query.
  def nearest_actg
    seq_len = params[:sequence_length].to_i
    a = params[:adenosine_count]&.to_i || params[:adenine_count].to_i
    c = params[:cytosine_count].to_i
    t = params[:thymine_count].to_i
    g = params[:guanine_count].to_i

    return render(json: { accessions: [] }) if seq_len.zero?

    range = ->(v) { (v * 0.9)..(v * 1.1) }

    # `sequence_length` is a varchar column, so it must be compared numerically
    # (cast to bigint) rather than as a string range — a lexicographic compare
    # wrongly excludes valid candidates across digit-count boundaries (e.g. a
    # 9.9 Mbp reference for a 10.5 Mbp query). The regex-guarded CASE keeps the
    # cast safe even if a row holds a non-numeric value. A/C/T/G are bigint
    # columns and compare correctly against the numeric ranges directly.
    len_lo = (seq_len * 0.9).floor
    len_hi = (seq_len * 1.1).ceil

    accessions = Genome.where(status: "complete")
                       .where(
                         "CASE WHEN sequence_length ~ '^[0-9]+$' " \
                         "THEN sequence_length::bigint END BETWEEN ? AND ?",
                         len_lo, len_hi
                       )
                       .where(adenine_count:  range.call(a))
                       .where(cytosine_count: range.call(c))
                       .where(thymine_count:  range.call(t))
                       .where(guanine_count:  range.call(g))
                       .limit(100)
                       .pluck(:accession_number)

    render json: { accessions: accessions }
  end
end
