class Api::GenomesController < Api::BaseController
  # GET /api/genomes
  #
  # Public, read-only list of completed reference genomes. Used by the
  # Compare-Genomes picker so users can only pick from genomes that are
  # fully built in the DB. Mirrors the row-shape of the internal
  # `references` action but with the display-friendly fields the picker
  # needs and without the shared-secret guard (these fields are already
  # surfaced elsewhere — genome name, species, kingdom, counts).
  def index
    page = Integer(params.fetch(:page, "1").to_s, 10, exception: false)
    per_page = Integer(params.fetch(:per_page, "100").to_s, 10, exception: false)
    unless page && page.between?(1, 1_000_000) && per_page && per_page.between?(1, 500)
      return render_error("page must be between 1 and 1000000; per_page must be between 1 and 500")
    end

    scope = Genome.where(status: "complete")
    total = scope.count
    genomes = scope.order(:species, :accession_number)
                    .offset((page - 1) * per_page).limit(per_page)
                    .pluck(:accession_number, :genome_name, :common_name,
                           :species, :kingdom, :chromosome_count, :sequence_length)
                    .map do |row|
      {
        accession_number: row[0],
        genome_name:      row[1],
        common_name:      row[2],
        species:          row[3],
        kingdom:          row[4],
        chromosome_count: row[5],
        sequence_length:  row[6]
      }
    end

    render json: {
      genomes: genomes, total: total, page: page, per_page: per_page,
      next_page: page * per_page < total ? page + 1 : nil
    }
  end

  # GET /api/genomes/autocomplete?q=search_term (or query=)
  #
  # The ten best GenomeSearch matches, in its order.
  def autocomplete
    query = (params[:q].presence || params[:query]).to_s
    genomes = GenomeSearch.call(query, limit: 10)

    render json: genomes.map { |g|
      {
        accession_number: g.accession_number,
        genome_name: g.genome_name,
        species: g.species
      }
    }
  end

  # GET /api/genomes/lookup/:accession
  #
  # What the View Reference Genome tab (ReferenceSpeciesSelector) opens or
  # explains: a built genome opens, any other shows its status.
  #
  # Response shape:
  #   { status:        "found" | "valid" | "invalid",
  #     accession:     "GCF_...",
  #     in_database:   bool,
  #     is_built:      bool,          # only meaningful when status == "found"
  #     genome_status: "complete" | "reference" | ..., # only for "found"
  #     genome:        { ...DB fields... },            # only for "found"
  #     summary:       { reports: [...] },             # NCBI datasets summary, only for "valid"
  #     message:       human-readable }
  def lookup
    accession = params[:accession].to_s.strip

    unless accession.start_with?("GCF_", "GCA_")
      return render json: { detail: "Invalid accession format. Must start with GCF_ or GCA_" },
                    status: :bad_request
    end

    genome   = Genome.find_by(accession_number: accession)
    is_built = genome.present? && genome.status.to_s == "complete"

    if genome
      return render json: {
        status:        "found",
        accession:     accession,
        in_database:   true,
        is_built:      is_built,
        genome_status: genome.status,
        genome: {
          accession_number: genome.accession_number,
          paired_accession: genome.paired_accession,
          genome_name:      genome.common_name.presence || genome.genome_name,
          sequence_length:  genome.sequence_length,
          chromosome_count: genome.chromosome_count,
          genes:            genome.read_attribute(:genes),
          protein_coding:   genome.protein_coding,
          created_at:       genome.created_at&.iso8601
        },
        message: lookup_message(genome, is_built)
      }
    end

    # Only an accession EUGLID does not hold needs NCBI to say whether it exists.
    summary = fetch_ncbi_summary(accession)
    return if performed? # fetch_ncbi_summary rendered the error

    if summary
      return render json: {
        status:      "valid",
        accession:   accession,
        in_database: false,
        summary:     summary,
        message:     "Valid RefSeq accession, not in EUGLID's collection."
      }
    end

    render json: {
      status:      "invalid",
      accession:   accession,
      in_database: false,
      message:     "Accession not found in NCBI RefSeq."
    }
  end

  # Maps the public rank names used by the frontend to the actual Genome
  # column names. `class` and `order` are reserved Ruby/SQL keywords so the
  # corresponding columns are stored as `class_name` / `order_name`.
  TAXONOMY_LEVELS = %w[kingdom phylum class order family genus species].freeze
  TAXONOMY_LEVEL_COLUMNS = {
    "kingdom" => :kingdom,
    "phylum"  => :phylum,
    "class"   => :class_name,
    "order"   => :order_name,
    "family"  => :family,
    "genus"   => :genus,
    "species" => :species
  }.freeze
  # The kingdom-level option for genomes NCBI gives no kingdom: protist
  # lineages (Apicomplexa, Euglenozoa, diatoms, red algae, ...). Animals,
  # plants and fungi all have one. The tree view uses the same name.
  PROTISTS = GenomeTaxonomyTree::PROTISTS

  # GET /api/genomes/taxonomy/browse?path=[{"level":"kingdom","value":"Fungi"}]
  #
  # Drives the TaxonomyBrowser React component. `path` is the JSON-encoded list
  # of {level, value} choices locked in so far (empty on first load). Starting
  # at the rank *after* the last entry, this walks DOWN the ladder and
  # auto-advances through every rank that offers no real choice, so the user
  # jumps straight to the next point where the lineage actually diverges:
  #
  #   * a rank with exactly one option is collapsed (its lone value is appended
  #     to the path and flagged `auto: true`), and
  #   * a rank with no data at all (a gap in this lineage) is skipped entirely.
  #
  # It stops at the first rank that branches (>= 2 distinct values), returning
  # those as `taxa` with per-option genome counts and `level` set to that rank.
  # If the ladder collapses all the way to a single leaf, it instead returns the
  # matching `genomes` (with `level: null`). The response echoes the fully
  # expanded `path` — including the auto-advanced ranks — so the UI can render
  # the whole breadcrumb without re-deriving it.
  #
  # Retired genomes are left out. A genome that NCBI gives no rank at a level
  # is still offered there, so no genome drops out of the tree:
  #
  #   * at the kingdom level, under "Protists" (value "" and a `label`),
  #     because NCBI gives protist lineages no kingdom;
  #   * below it, by its next rank down, with that rank as the option's own
  #     `level`. Turtles have no class, so under Chordata the class choice
  #     lists Testudines (level "order") beside Aves and Mammalia.
  #
  # A rank is a gap only when no genome in the lineage has it.
  def browse_taxonomy
    path = parse_taxonomy_path(params[:path])
    return render_error("Invalid path") if path.nil?
    return render_error("Invalid level") unless path.all? { |entry| TAXONOMY_LEVEL_COLUMNS.key?(entry[:level]) }

    scope = path.reduce(Genome.not_suppressed) { |s, entry| taxonomy_filter(s, entry[:level], entry[:value]) }
    # Each genome's ranks, kingdom first, and its common name. A genome with no
    # rank cannot be placed.
    entries = scope.pluck(*TAXONOMY_LEVEL_COLUMNS.values, :common_name)
                   .map { |row| [ row[0...-1].map(&:presence), row.last.presence ] }
                   .reject { |ranks, _| ranks.all?(&:nil?) }

    start_index = path.empty? ? 0 : TAXONOMY_LEVELS.index(path.last[:level]) + 1

    (start_index...TAXONOMY_LEVELS.size).each do |index|
      level = TAXONOMY_LEVELS[index]
      options = entries.filter_map { |ranks, _| taxonomy_option(ranks, index) }.tally
      next if options.keys.none? { |option_level, _| option_level == level } # gap: no genome has this rank

      if options.size == 1
        value = options.keys.first.last
        path << { level: level, value: value.to_s, auto: true }
        scope = taxonomy_filter(scope, level, value)
        entries = entries.select { |ranks, _| ranks[index] == value }
        next # single option — collapse straight past it
      end

      taxa = options.map do |(option_level, value), count|
        { taxon: value.to_s, count: count, level: (option_level unless option_level == level),
          label: taxonomy_label(option_level, value),
          common_names: taxonomy_common_names(entries, index, [ option_level, value ], count) }.compact
      end
      taxa.sort_by! { |t| [ t[:taxon].empty? ? 1 : 0, t[:taxon].downcase ] }
      return render json: { path: label_taxonomy_path(path), level: level, taxa: taxa, genomes: [] }
    end

    # Ladder exhausted: the lineage collapsed to a single leaf — return its genomes.
    genomes = scope.order(:species, :accession_number).limit(100).map { |g| serialize_genome_for_search(g) }
    render json: { path: label_taxonomy_path(path), level: nil, taxa: [], genomes: genomes }
  end

  # Compact catalogue metadata for the interactive tree, including every
  # non-retired assembly even when its taxonomy is incomplete.
  def taxonomy_tree
    render json: GenomeTaxonomyTree.call
  end

  # GET /api/genomes/taxonomy/search?query=garden%20pea&limit=50
  #
  # GenomeSearch over every name a genome goes by (common and scientific
  # names, NCBI synonyms and other common names, genus, family, accession),
  # best match first. Used by the Reference Species search and the
  # TaxonomySearch component. Returns the rich genome shape (taxonomy_display,
  # protein_count, busco_score, ...) the TaxonomyBrowser also lists.
  def search_taxonomy
    limit = (params[:limit].presence || 50).to_i.clamp(1, 100)
    genomes = GenomeSearch.call(params[:query], limit: limit).to_a
    # Each result's species card, so the result can show its picture and lead.
    cards = SpeciesProfile.summaries_for(genomes.map(&:species))

    render json: { results: genomes.map { |g| serialize_genome_for_search(g).merge(card: cards[g.species]).compact } }
  end

  # GET /api/genome?accession=GCF_000001
  #
  # Returns an envelope consumed by GenomeViewer.jsx / FASTAViewer.jsx:
  #   { accession_number, genome_name, sequence_length, chromosome_count,
  #     genes, protein_coding, non_coding, pseudogene, other_genes,
  #     cgview_json: "<stringified CGView JSON>" }
  #
  # The viewer does `JSON.parse(response.data.cgview_json)` so `cgview_json`
  # MUST be a string (not a parsed object). If the on-disk file is gzipped
  # (cgview.json.gz) we transparently decompress it here — the frontend can't
  # decompress itself.
  def genome_data
    accession = params[:accession]
    return render_error("accession is required") if accession.blank?

    genome = Genome.find_by(accession_number: accession)
    return render_not_found("Genome") unless genome

    cgview_json_string = load_cgview_json_string(genome)
    return render_not_found("Genome data") if cgview_json_string.nil?

    render json: {
      accession_number: genome.accession_number,
      genome_name:      genome.common_name.presence || genome.genome_name,
      sequence_length:  genome.sequence_length,
      chromosome_count: genome.chromosome_count,
      # read_attribute: `Genome#genes` is overridden by the has_many :genes
      # association, so plain `genome.genes` returns a CollectionProxy here.
      # The frontend needs an integer count.
      genes:            genome.read_attribute(:genes),
      protein_coding:   genome.protein_coding,
      non_coding:       genome.non_coding,
      pseudogene:       genome.pseudogene,
      other_genes:      genome.other_genes,
      # Whether `gene_structures` has anything to serve for this genome. The
      # viewer skips its zoom-triggered exon fetch entirely when false, so a
      # genome that hasn't had the enrichment pass behaves exactly as before.
      has_gene_structures: genome.gene_structures?,
      # Whether any TF → target edges are loaded. The viewer offers its
      # Regulation view only when true; most references have no source.
      has_regulation:   genome.gene_interactions.exists?,
      # One entry per persisted contig, keyed by the accession the CGView JSON
      # names its contigs by. The viewer labels the backbone and the chromosome
      # filters from `name` (I, II, MT, 2L, X) and counts organelles from
      # `molecule_type`; both fall back gracefully for a genome the assembly
      # metadata backfill has not reached (name == accession, type nil).
      # Served from the rows rather than baked into cgview.json.gz so the
      # 1,400 maps built before 2026-09-18 need no rewrite.
      contigs:          genome.chromosomes.order(:id).map(&:as_contig),
      karyotype:        ReferenceKaryotype.read(genome.accession_number),
      # NCBI assembly report blocks (see AssemblyMetadataLoader); {} until fetched.
      assembly_stats:   genome.assembly_stats || {},
      assembly_info:    genome.assembly_info || {},
      annotation_info:  genome.annotation_info || {},
      annotation_release: genome.annotation_release,
      # Share of coding genes with UniProt, InterPro and GO from the gene-record
      # pass (AnnotationCoverage); nil until `genomes:refresh_annotation` reaches it.
      annotation_coverage: AnnotationCoverage.for(genome)&.as_json,
      cgview_json:      cgview_json_string
    }
  end

  # GET /api/fastaGenome?accession=GCF_000001
  def fasta_genome
    accession = params[:accession]
    return render_error("accession is required") if accession.blank?

    genome = Genome.find_by(accession_number: accession)
    return render_not_found("Genome") unless genome

    # When the genome has an on-disk reference FASTA, read contigs from it and
    # skip loading the (large) sequence column; otherwise fall back to the column.
    fasta_path = genome.reference_fasta_path
    cols = fasta_path.present? ? %i[chr_accession sequence_length] : %i[chr_accession sequence sequence_length]
    chromosomes = genome.chromosomes.order(:chr_accession).select(*cols)

    render json: {
      accession_number: genome.accession_number,
      genome_name: genome.genome_name,
      chromosomes: chromosomes.map { |c|
        {
          accession: c.chr_accession,
          sequence: ReferenceSequence.contig(c, fasta_path: fasta_path),
          length: c.sequence_length
        }
      }
    }
  end

  # GET /api/visibleRange?accession=GCF_000001&start=0&stop=10000&chromosome=NC_001
  def visible_range
    accession = params[:accession]
    return render_error("accession is required") if accession.blank?

    genome = Genome.find_by(accession_number: accession)
    return render_not_found("Genome") unless genome

    contig = params[:contig]
    start_pos = params[:start].to_i
    stop_pos = params[:stop].to_i

    chromosome = Chromosome.find_by(genome_id: genome.id, chr_accession: contig)
    visible_sequence = ReferenceSequence.window(chromosome, start_pos, stop_pos,
                                                fasta_path: genome.reference_fasta_path)

    render json: {
      sequence: visible_sequence,
      length: visible_sequence.length
    }
  end

  # GET /api/geneAnnotation
  #   Primary (cgview click): geneID=<NCBI integer> chromosomeAccession=<NC_001134.8>
  #                           [accession=<genome>], answered from that genome only
  #   Fallback (legacy):      accession=<genome> gene|name|locus_tag=<identifier>
  def gene_annotation
    gene_id = params[:geneID].presence || params[:gene_id].presence
    chromosome_accession = params[:chromosomeAccession].presence || params[:chromosome_accession].presence

    if gene_id.present? && chromosome_accession.present?
      genome_id = Genome.where(accession_number: params[:accession]).pick(:id) if params[:accession].present?
      exact = Gene.where(gene_id: gene_id.to_i, chromosome_accession: chromosome_accession)
      exact = exact.where(genome_id: genome_id) if genome_id
      gene = exact.order(:id).first
      unless gene
        # No row for this GeneID on the clicked contig: a pseudoautosomal Y
        # locus, or a gene whose only row sits on another contig of the same
        # assembly, until the genome's rows are rebuilt per locus. Fall back
        # within that genome only; GeneIDs repeat across assemblies of one
        # species, and a T2T row must never answer a GRCh38 click.
        genome_id ||= Chromosome.where(chr_accession: chromosome_accession).pick(:genome_id)
        gene = Gene.where(genome_id: genome_id, gene_id: gene_id.to_i).order(:id).first if genome_id
      end
      return render_not_found("Gene") unless gene
      return render json: serialize_gene(gene)
    end

    accession = params[:accession]
    gene_identifier = params[:gene] || params[:name] || params[:locus_tag]

    return render_error("geneID and chromosomeAccession (or accession and gene) are required") if accession.blank? || gene_identifier.blank?

    genome = Genome.find_by(accession_number: accession)
    return render_not_found("Genome") unless genome

    gene = genome.genes.find_by(name: gene_identifier) ||
           genome.genes.find_by(symbol: gene_identifier) ||
           genome.genes.find_by(locus_tag: gene_identifier)

    return render_not_found("Gene") unless gene

    render json: serialize_gene(gene)
  end

  # A bounded, ranked page of TF → target evidence; filters run before paging.
  def regulatory_interactions
    genome = Genome.find_by(accession_number: params[:accession])
    return render_not_found("Genome") unless genome

    render json: RegulatoryData::Explorer.new(genome, params).call
  rescue ArgumentError => e
    render_error(e.message)
  end

  # The whole network counted: links per bin, per chromosome pair, top hubs.
  def regulatory_summary
    genome = Genome.find_by(accession_number: params[:accession])
    return render_not_found("Genome") unless genome

    render json: RegulatoryData::GenomeSummary.new(genome, params).call
  rescue ArgumentError => e
    render_error(e.message)
  end

  # One gene's regulators and targets, combined per partner across sources.
  def regulatory_gene
    genome = Genome.find_by(accession_number: params[:accession])
    return render_not_found("Genome") unless genome

    render json: RegulatoryData::GeneFocus.new(genome, params).call
  rescue RegulatoryData::GeneFocus::NotFound => e
    render json: { error: e.message }, status: :not_found
  rescue ArgumentError => e
    render_error(e.message)
  end

  def regulatory_elements
    genome = Genome.find_by(accession_number: params[:accession])
    return render_not_found("Genome") unless genome

    filters = params.permit(:gene, :contig, :start, :stop, :biosample, :class, :accessible_only, :offset)
    render json: RegulatoryData::Elements.new(genome, filters).call
  rescue ArgumentError => e
    render_error(e.message)
  rescue RegulatoryData::Elements::Unavailable => e
    render json: { error: e.message }, status: :service_unavailable
  end

  # GET /api/genomes/:accession/known_variants?contig=&start=&stop=[&classes=all]
  #
  # ClinVar's variants in one window of the GRCh38 map, pathogenic side by
  # default (X9). ClinVar's classification, never a suggestion of EUGLID's.
  def known_variants
    render json: KnownVariation.new(params[:accession])
                               .clinvar(contig: params[:contig], start: params[:start], stop: params[:stop],
                                        classes: params[:classes])
  rescue KnownVariation::Unavailable => e
    render_error(e.message, status: :not_found)
  rescue ArgumentError, TypeError => e
    render_error(e.message)
  end

  # GET /api/genomes/:accession/gene_constraint
  #
  # gnomAD LOEUF, pLI and missense z per gene symbol, for colouring the GRCh38
  # map's genes by constraint (X9).
  def gene_constraint
    expires_in 1.hour, public: true
    render json: KnownVariation.new(params[:accession]).gene_constraint_json
  rescue KnownVariation::Unavailable => e
    render_error(e.message, status: :not_found)
  end

  # GET /api/genomes/:accession/gene_structures?contig=&start=&stop=
  #
  # Exon/intron structure for the transcripts overlapping one visible window,
  # already shaped as CGView features with a `locations` array. The fork's
  # `Feature#draw` renders each location as a block and joins them with thin
  # connector arcs, which is the exon/intron rendering — see
  # app/javascript/lib/cgview-js/src/Feature.js.
  #
  # Windowed rather than baked into cgview.json on purpose: human ships ~1.6M
  # exons across ~170k transcripts, and the base CGView JSON is already 27 MB
  # uncompressed at gene granularity. Exon structure is also sub-pixel until the
  # viewer is zoomed in, so there is nothing to show at whole-genome scale.
  #
  # `all_isoforms=1` returns every transcript in the window instead of only the
  # representative one per gene.
  def gene_structures
    genome = Genome.find_by(accession_number: params[:accession])
    return render_not_found("Genome") unless genome

    contig = params[:contig].to_s
    return render_error("contig is required") if contig.blank?

    start_bp = params[:start].to_i
    stop_bp  = params[:stop].to_i
    return render_error("stop must be greater than or equal to start") if stop_bp < start_bp

    # A hard cap keeps a zoomed-out request from selecting a whole chromosome's
    # transcripts. The viewer only calls this once it is zoomed in past the
    # gene-level threshold, so hitting the cap means the window is too wide to
    # draw usefully anyway; `truncated` tells the client to keep the gene-level
    # track instead.
    # NB: do NOT write this as `to_i.clamp(1, n).nonzero? || default` — an
    # absent param becomes 0, clamp raises it to 1, and the default never
    # applies, silently capping the window at a single transcript.
    requested = params[:limit].to_i
    limit = requested.positive? ? [ requested, 20_000 ].min : 5_000

    scope = genome.transcripts.overlapping(contig, start_bp, stop_bp)
    scope = scope.representative unless params[:all_isoforms].to_s == "1"

    rows = scope.order(:start).limit(limit + 1).to_a
    truncated = rows.size > limit
    rows = rows.first(limit) if truncated

    render json: {
      genome_accession: genome.accession_number,
      contig: contig,
      start: start_bp,
      stop: stop_bp,
      total: rows.size,
      truncated: truncated,
      all_isoforms: params[:all_isoforms].to_s == "1",
      features: rows.map(&:to_cgview_feature)
    }
  end

  # GET /api/genomes/:accession/gene_sequence?geneID=&contig=[&transcript=]
  #
  # The exon/intron segmentation of one transcript's genomic span, for the gene
  # card's expanded sequence view. Boundaries are always returned; the bases are
  # included only when the span is small enough to be worth rendering
  # (`has_sequence`), so a 280 kb gene still shows where its exons are.
  def gene_sequence
    genome = Genome.find_by(accession_number: params[:accession])
    return render_not_found("Genome") unless genome

    transcript = find_transcript(genome)
    return render_not_found("Transcript") unless transcript

    chromosome = genome.chromosomes.find_by(chr_accession: transcript.chromosome_accession)

    render json: GeneSequenceSegments.new(
      transcript,
      chromosome: chromosome,
      fasta_path: genome.reference_fasta_path
    ).call
  end

  # GET /api/genomes/:accession/gene_search?q=
  #
  # Genes whose synonym, isoform accession, UniProt accession, symbol, locus
  # tag or Gene ID equals the query, for the map's search box. The map finds
  # symbols and descriptions in its own features as the user types; see
  # GeneSearch for what this adds.
  def gene_search
    genome = Genome.find_by(accession_number: params[:accession])
    return render_not_found("Genome") unless genome

    query = params[:q].to_s.strip
    return render_error("q is required") if query.empty?
    return render_error("q is longer than 100 characters") if query.length > 100

    render json: { genome_accession: genome.accession_number, query: query, genes: GeneSearch.new(genome, query).call }
  end

  METABOLITE_COLUMNS = %i[euklid_id name formula average_mass mono_mass smiles inchikey chebi_id hmdb_id].freeze

  # GET /api/genomes/:accession/metabolites?page=&per_page=&q=
  #
  # One page of the species' metabolome for the genome page's table, ordered by
  # name. `q` matches name, formula, EUGLID, ChEBI and HMDB identifiers.
  # SMILES travels with each row so the browser can draw the structure.
  def metabolites
    genome = Genome.find_by(accession_number: params[:accession])
    return render_not_found("Genome") unless genome

    page = Integer(params.fetch(:page, "1").to_s, 10, exception: false)
    per_page = Integer(params.fetch(:per_page, "10").to_s, 10, exception: false)
    unless page && page.between?(1, 1_000_000) && per_page && per_page.between?(1, 100)
      return render_error("page must be between 1 and 1000000; per_page must be between 1 and 100")
    end

    query = params[:q].to_s.strip
    return render_error("q is longer than 100 characters") if query.length > 100

    scope = metabolites_matching(genome_metabolites(genome), query)
    total = scope.count
    rows = scope.offset((page - 1) * per_page).limit(per_page).pluck(*METABOLITE_COLUMNS)

    render json: {
      genome_accession: genome.accession_number,
      metabolome_size: query.empty? ? total : genome_metabolites(genome).count,
      query: query, total: total, page: page, per_page: per_page,
      next_page: page * per_page < total ? page + 1 : nil,
      metabolites: rows.map { |row| metabolite_json(row) }
    }
  end

  # GET /api/genomes/:accession/metabolites/download
  #
  # All exportable metabolites in the species' metabolome as a TSV.
  def metabolites_download
    genome = Genome.find_by(accession_number: params[:accession])
    return render_not_found("Genome") unless genome

    require "csv"
    tsv = CSV.generate(col_sep: "\t") do |out|
      # The column is euklid_id, an old spelling; the file says EUGLID.
      out << METABOLITE_COLUMNS.map { |column| column == :euklid_id ? "euglid_id" : column.to_s }
      genome_metabolites(genome).pluck(*METABOLITE_COLUMNS).each { |row| out << row }
    end
    send_data tsv, filename: "#{genome.accession_number}_metabolome.tsv", type: "text/tab-separated-values"
  end

  private

  # Through a subquery rather than the has_many join, so a duplicated
  # metabolome row cannot list a metabolite twice.
  def genome_metabolites(genome)
    Metabolite.where(export: true, id: Metabolome.where(genome_id: genome.id).select(:metabolite_id))
              .order(:euklid_id)
  end

  def metabolites_matching(scope, query)
    return scope if query.empty?

    pattern = "%#{ActiveRecord::Base.sanitize_sql_like(query)}%"
    scope.where("metabolites.name ILIKE :p OR metabolites.formula ILIKE :p OR metabolites.euklid_id ILIKE :p " \
                "OR metabolites.chebi_id ILIKE :p OR metabolites.hmdb_id ILIKE :p", p: pattern)
  end

  def metabolite_json(row)
    METABOLITE_COLUMNS.zip(row).to_h.tap do |json|
      json[:average_mass] = json[:average_mass]&.to_f
      json[:mono_mass] = json[:mono_mass]&.to_f
    end
  end

  def lookup_message(genome, is_built)
    return "Genome found in database and ready to use" if is_built
    return "EUGLID has not built this genome yet" unless genome.status == GenomeSuppression::STATUS

    replacement = genome.superseded_by.presence
    "#{genome.accession_number} has been retired#{"; use #{replacement} instead" if replacement}"
  end

  # The transcript to segment: an explicit accession when given, otherwise the
  # gene's representative isoform. Matched on the stable NCBI identifiers for
  # the same reason `transcripts_for_gene` is — the gene foreign key may point
  # at a duplicate row.
  def find_transcript(genome)
    scope = genome.transcripts

    if params[:transcript].present?
      # On the gene's own contig: a pseudoautosomal transcript has the same
      # accession on X and on Y.
      scope = scope.where(chromosome_accession: params[:contig]) if params[:contig].present?
      return scope.find_by(transcript_accession: params[:transcript])
    end

    gene_id = params[:geneID].presence || params[:gene_id].presence
    return nil if gene_id.blank?

    scope = scope.where(ncbi_gene_id: gene_id.to_s)
    scope = scope.where(chromosome_accession: params[:contig]) if params[:contig].present?
    scope.order(is_representative: :desc, exon_count: :desc).first
  end

  # A Gene row plus the exon/intron structure of its transcripts, when the
  # gene-structure pass has run for that genome. The gene card shows the
  # representative transcript's structure and counts the isoforms; `transcripts`
  # is empty for a genome that hasn't been enriched, and the card omits the
  # section rather than showing zeroes.
  def serialize_gene(gene)
    payload = gene.as_json(except: [ :created_at, :updated_at ])
    # The contig's display name for the card's Chromosome row; nil until the
    # assembly metadata backfill has named it, and the card then shows the
    # accession alone as before.
    contig = Chromosome.find_by(chr_accession: gene.chromosome_accession) if gene.chromosome_accession.present?
    payload["chromosome_name"] = contig&.name.presence
    payload["chromosome_molecule_type"] = contig&.molecule_type
    # `xrefs`, `biotype` and `biotype_family` are on the row itself (as_json
    # above already carries them); nil until the gene-locus pass has run, and
    # the card then shows no Resources section rather than a dead link.
    scope = transcripts_for_gene(gene)
    payload["transcripts"] = scope.order(is_representative: :desc, exon_count: :desc)
                                  .limit(25).map { |t| serialize_transcript_summary(t) }
    payload["transcript_count"] = scope.count
    # PathBank pathways the gene takes part in; the card pages through them.
    payload["pathways"] = gene.pathways.order(:name).pluck(:name, :smpdb_id)
                              .map { |name, smpdb_id| { name: name, smpdb_id: smpdb_id } }
    payload["metabolites"] = gene.metabolites.where(export: true).order(:euklid_id)
                                 .pluck(*METABOLITE_COLUMNS).map { |row| metabolite_json(row) }
    payload
  end

  # Transcripts belonging to `gene`, matched on the stable NCBI identifiers
  # rather than on `transcripts.gene_id` alone, and only on the row's own
  # contig.
  #
  # The foreign key is not sufficient on its own: a genome whose rows predate
  # genomes:refresh_annotation can have its transcripts linked to another row
  # of the same gene, and the card would then show no structure at all. The
  # contig is required because a row is one locus: a pseudoautosomal gene's X
  # row must not list its Y transcripts, which share its GeneID.
  def transcripts_for_gene(gene)
    scope = Transcript.where(genome_id: gene.genome_id)
    scope = scope.where(chromosome_accession: gene.chromosome_accession) if gene.chromosome_accession.present?
    clauses = []
    binds = {}

    clauses << "transcripts.gene_id = :fk"
    binds[:fk] = gene.id

    if gene.gene_id.present?
      clauses << "transcripts.ncbi_gene_id = :ncbi"
      binds[:ncbi] = gene.gene_id.to_s
    end

    if gene.transcript_accession.present?
      clauses << "transcripts.transcript_accession = :tx"
      binds[:tx] = gene.transcript_accession
    end

    scope.where(clauses.join(" OR "), **binds)
  end

  def serialize_transcript_summary(transcript)
    {
      transcript_accession: transcript.transcript_accession,
      protein_accession:    transcript.protein_accession,
      feature_type:         transcript.feature_type,
      biotype:              transcript.gene_biotype,
      product:              transcript.product,
      start:                transcript.start,
      stop:                 transcript.stop,
      orientation:          transcript.orientation,
      exon_count:           transcript.exon_count,
      intron_count:         transcript.intron_count,
      spliced_length:       transcript.spliced_length,
      coding_length:        transcript.coding_length,
      exons:                transcript.exons,
      # Genomic [start, stop] pairs, ascending on either strand, as the GFF3
      # walk split them: the card's gene model draws UTRs thin and CDS thick.
      cds:                  transcript.cds,
      utr5:                 transcript.utr5,
      utr3:                 transcript.utr3,
      is_representative:    transcript.is_representative,
      pseudo:               transcript.pseudo,
      # NCBI's selection tags (MANE Select, RefSeq Select), for the card's
      # isoform selector.
      tags:                 transcript.tags
    }
  end

  # Shape consumed by TaxonomyBrowser/TaxonomySearch result rows. Mirrors the
  # fields the React components access on each genome so optional ones (e.g.
  # `protein_count`, `busco_score`) can be conditionally rendered.
  # Parse the JSON `path` param into an ordered array of {level:, value:, auto:}
  # hashes. Returns [] for a blank param and nil when the JSON is malformed or
  # the wrong shape (so the action can reject it). The `auto` flag is preserved
  # across round-trips so the UI keeps distinguishing auto-advanced ranks from
  # ranks the user actually chose.
  def parse_taxonomy_path(raw)
    return [] if raw.blank?

    parsed = JSON.parse(raw)
    return nil unless parsed.is_a?(Array)

    parsed.map do |entry|
      return nil unless entry.is_a?(Hash) && entry["level"].present? && entry.key?("value")

      hash = { level: entry["level"].to_s, value: entry["value"].to_s }
      hash[:auto] = true if entry["auto"]
      hash
    end
  rescue JSON::ParserError
    nil
  end

  # A blank value selects the genomes without that rank ("Protists" at the kingdom).
  def taxonomy_filter(scope, level, value)
    scope.where(TAXONOMY_LEVEL_COLUMNS.fetch(level) => value.presence || [ nil, "" ])
  end

  # What a genome offers at TAXONOMY_LEVELS[index], as [level, value]. At the
  # kingdom that is its kingdom, nil included. Below it, its rank at the level
  # or else its next rank down; nil when it has no rank at or below the level.
  def taxonomy_option(ranks, index)
    return [ "kingdom", ranks[0] ] if index.zero?

    found = (index...ranks.size).find { |i| ranks[i] }
    found && [ TAXONOMY_LEVELS[found], ranks[found] ]
  end

  # Up to three common names of the genomes under a small option, so a reader
  # who knows the organism as "garden pea" can tell which genus to open
  # (Lathyrus). Larger options would show an arbitrary few; they get none.
  TAXONOMY_COMMON_NAME_HINT_MAX = 5

  def taxonomy_common_names(entries, index, option, count)
    return if count > TAXONOMY_COMMON_NAME_HINT_MAX

    entries.filter_map { |ranks, name| name if taxonomy_option(ranks, index) == option }.uniq.first(3).presence
  end

  def taxonomy_label(level, value)
    PROTISTS if level == "kingdom" && value.blank?
  end

  def label_taxonomy_path(path)
    path.map do |entry|
      label = taxonomy_label(entry[:level], entry[:value])
      label ? entry.merge(label: label) : entry
    end
  end

  def serialize_genome_for_search(genome)
    taxonomy_parts = [
      genome.kingdom, genome.phylum, genome.class_name, genome.order_name,
      genome.family, genome.genus, genome.species
    ].reject(&:blank?)

    {
      accession_number: genome.accession_number,
      paired_accession: genome.paired_accession,
      genome_name:      genome.common_name.presence || genome.genome_name,
      common_name:      genome.common_name.presence,
      scientific_name:  genome.species.presence || genome.genome_name,
      other_names:      genome.other_names_list,
      species:          genome.species,
      genus:            genome.genus,
      family:           genome.family,
      kingdom:          genome.kingdom,
      taxonomy_display: taxonomy_parts.join(" › "),
      status:          genome.status,
      chromosome_count: genome.chromosome_count,
      genes:            genome.read_attribute(:genes),
      protein_coding:   genome.protein_coding,
      protein_count:    genome.protein_count,
      busco_score:      genome.busco_score
    }
  end

  # Return the CGView JSON as a string (either from the `cgview_json` jsonb
  # column or from the on-disk `cgview_json_path`, transparently decompressing
  # `.gz` files). Returns nil when no data is available.
  def load_cgview_json_string(genome)
    if genome.cgview_json.present? &&
       !(genome.cgview_json.is_a?(Hash) && genome.cgview_json.empty?)
      return genome.cgview_json.is_a?(String) ? genome.cgview_json : genome.cgview_json.to_json
    end

    path = genome.cgview_json_path.to_s
    return nil if path.blank? || !File.exist?(path)

    if path.end_with?(".gz")
      require "zlib"
      Zlib::GzipReader.open(path, &:read)
    else
      File.read(path)
    end
  end

  # Proxy to the bioservice's /accession/:accession/summary endpoint which
  # wraps `datasets summary genome accession <X>`. Returns the parsed JSON on
  # success, or renders + returns an ActionDispatch::Response for the caller
  # to short-circuit on. Returns nil when NCBI cleanly reports "not found"
  # (caller then renders a status: "invalid" payload).
  def fetch_ncbi_summary(accession)
    BioServiceClient.get("/accession/#{accession}/summary")
  rescue BioServiceClient::Unavailable => e
    Rails.logger.warn("[genomes#lookup] bioservice unavailable: #{e.message}")
    render json: { detail: "Bioservice is currently unavailable. Please try again later." },
           status: :service_unavailable
  rescue BioServiceClient::Error => e
    case e.status
    when 400
      render json: { detail: "Invalid or unknown accession: #{accession}" }, status: :bad_request
    when 503
      render json: { detail: "NCBI API is currently unavailable. Please try again later." },
             status: :service_unavailable
    else
      Rails.logger.warn("[genomes#lookup] bioservice error (#{e.status}): #{e.message}")
      nil # treat as "not found in NCBI"
    end
  end
end
