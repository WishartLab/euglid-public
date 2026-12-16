# Read API over the canonical variant schema: what a run can support, what the
# filter cascade did, and the candidates it surfaced.
#
# `#show` is the reproducibility receipt in JSON form — assembly, provider, tool
# and pipeline versions, record counts, and per pass the filter set's name, version
# and definition_hash. A pass the run could not evaluate is reported as
# `evaluated: false` with the fields it lacked, never as zero matches.
#
# Reads are authorized through JobAuthorization (owner, public example, or an
# active read-only share permission). An unauthorized run is indistinguishable
# from a missing one, because run ids are sequential integers.
class Api::AnalysisRunsController < Api::BaseController
  MAX_PER_PAGE = 200
  # Bounds the OFFSET. Paging that deep into a candidate list is a scan, not a
  # request anyone meant to make.
  MAX_PAGE = 10_000

  # CGView plots the whole genome at once, so these bound the response rather
  # than a viewport: the candidate scope is tens of rows and the full scope tens
  # of thousands, both of which fit one columnar payload.
  MAP_DEFAULT_MAX = 50_000
  MAP_RANGE_MAX = 50_000
  MAP_DETAIL_MAX = 50
  # A copy-number call can span hundreds of genes; a map hover names the first
  # few and says how many it left out.
  MAP_GENE_LIMIT = 3
  MAP_GENE_FIELDS = %w[cnv_gene_symbols sv_gene_symbols gene_symbol dbnsfp_gene_symbol
                       pext_gene_symbol clinvar_gene_symbol].freeze
  DENSITY_BINS = 1_000

  # VariantOverlay's glyph vocabulary: 0=SNP 1=INS 2=DEL 3=DUP 4=INV 5=SV
  # 6=COMPLEX 7=UNKNOWN. A spanning deletion is UNKNOWN rather than DEL — it is a
  # placeholder for a deletion recorded elsewhere, and drawing it as one more
  # deletion would show the same event twice on the map.
  GLYPH_TYPE = {
    Allele::SNV => 0, Allele::INS => 1, Allele::DEL => 2, Allele::DUP => 3,
    Allele::INV => 4, Allele::BND => 5, Allele::CNV => 5,
    Allele::MNV => 6, Allele::INDEL => 6, Allele::SPANNING => 7, Allele::STR => 6
  }.freeze

  # GET /api/analysis_runs/:id
  def show
    run = find_run(params[:id])
    return render_not_found("Analysis run") unless run

    render json: run_json(run).merge(viewer: viewer_json)
  end

  # GET /api/jobs/:job_id/analysis_run
  #
  # The submitter holds a job_id, not a run id — this is the entry point from an
  # upload response. A job can only have one run today; take the newest if a
  # re-ingest ever produces more.
  def show_for_job
    job = Job.find_by(job_id: params[:job_id])
    return unless authorize_job_read!(job)

    run = AnalysisRun.where(job_id: job.id).order(id: :desc).first
    return render_not_found("Analysis run") unless run

    render json: run_json(run).merge(viewer: viewer_json)
  end

  # GET /api/analysis_runs/:id/variants
  #
  # Candidates the cascade surfaced, most likely to matter first. `pass=N` narrows
  # to variants surfaced by pass N or stricter; `inheritance=de_novo` narrows by
  # label; `q=` searches the evidence; `gene_panel=` and `phenotype=` narrow by the
  # two prioritization axes the pipeline computes and this endpoint did not expose.
  #
  # `sort=evidence` is the default and is a change: this returned
  # `first_pass_ordinal, allele_id` — pass, then ingest order — which on the
  # reference trio is 2,567 rows a reviewer has to read all of. `sort=pass`
  # restores it exactly.
  #
  # Every narrowing reports what it could not consult, in `unavailable_fields`,
  # using the same vocabulary a pass uses. An empty list because the gene evidence
  # was never loaded must not look like an empty list because nothing matched.
  def variants
    run = find_run(params[:id])
    return render_not_found("Analysis run") unless run

    narrowed = narrowed_scope(run)
    scope = narrowed.scope

    total    = scope.count
    per_page = params.fetch(:per_page, 50).to_i.clamp(1, MAX_PER_PAGE)
    page     = params.fetch(:page, 1).to_i.clamp(1, MAX_PAGE)

    sort = CandidateRanking.requested(params[:sort], run)
    rows = CandidateRanking.apply(scope, run, sort)
                           .includes(:allele)
                           .offset((page - 1) * per_page).limit(per_page)
                           .to_a

    render json: {
      total: total, page: page, per_page: per_page,
      # The order used, which is Exomiser's by default where the run has one, and
      # the orders this run can be read in.
      sort: sort,
      sorts: CandidateRanking.available(run),
      # Which ranking terms this run could actually answer with. A list that fell
      # through to pass order because no stage ever ran looks exactly like a ranked
      # one, and only this says which happened.
      ranking: CandidateRanking.availability(run),
      search: search_json(run, narrowed),
      variants: variants_json(run, rows)
    }
  end

  # GET /api/analysis_runs/:id/variants/position?allele_id=
  #
  # Where one variant falls in the list GET variants would show: its 1-based
  # place under the same filters and the same order, so the page can open the
  # list at the page that holds a variant chosen on the map, and step from it to
  # its neighbours. `position` is null when the filters leave the variant out.
  #
  # Answered for the surfaced candidates only. Placing one variant means ranking
  # every row before it, and ranking all of a whole genome's ingested variants
  # is the sort the list's own all-variants page makes, which already takes
  # minutes; a few thousand candidates rank in milliseconds.
  POSITION_LIMIT = 20_000

  def variant_position
    run = find_run(params[:id])
    return render_not_found("Analysis run") unless run

    allele_id = Integer(params[:allele_id].to_s, exception: false)
    return render_error("allele_id is required") unless allele_id

    sort = CandidateRanking.requested(params[:sort], run)
    position = unless map_scope_key == "all"
      CandidateRanking.position(narrowed_scope(run).scope, run, sort, allele_id, limit: POSITION_LIMIT)
    end
    render json: { allele_id: allele_id, sort: sort, position: position }
  end

  # GET /api/analysis_runs/:id/leading_candidates
  #
  # The run's strong candidates (LeadingCandidates): what the evidence panel's
  # "Is this the cause?" summary names when it asks whether anything else could
  # explain the patient.
  def leading_candidates
    run = find_run(params[:id])
    return render_not_found("Analysis run") unless run

    render json: LeadingCandidates.for(run)
  end

  # GET /api/analysis_runs/:id/clinvar_changes
  #
  # The run's candidates whose ClinVar classification changed since the run was
  # annotated (ClinvarChanges): reclassified, newly in ClinVar, or withdrawn.
  def clinvar_changes
    run = find_run(params[:id])
    return render_not_found("Analysis run") unless run

    render json: ClinvarChanges.for(run)
  end

  # GET /api/analysis_runs/:id/variants/:allele_id/structure
  #
  # The PDB chain and AlphaFold DB model that show this candidate's residue, with
  # their superposition, or the reason none is shown (VariantStructure). A 503
  # when the bioservice, or both structure sources, cannot be reached: an empty
  # card would read as "no structure exists".
  def structure
    run = find_run(params[:id])
    return render_not_found("Analysis run") unless run

    result = VariantStructure.for(run, params[:allele_id])
    return render_not_found("Variant") unless result

    render json: result
  rescue BioServiceClient::Error => error
    Rails.logger.warn("Structure lookup failed for run #{params[:id]} allele #{params[:allele_id]}: #{error.message}")
    render json: { error: "Protein structures cannot be fetched right now. Please retry in a minute." },
           status: :service_unavailable
  end

  # GET /api/analysis_runs/:id/variants/:allele_id/sequence
  #
  # The evidence panel's sequence view: the reference and altered bases in the
  # gene's direction, the reference and altered protein, and the UniProt
  # features the change reaches. Read from the run's annotation, the GRCh38
  # FASTA and the stored protein; nothing is sent anywhere.
  def sequence
    run = find_run(params[:id])
    return render_not_found("Analysis run") unless run

    result = VariantSequenceChange.for(run, params[:allele_id])
    return render_not_found("Variant") unless result

    render json: result
  end

  # GET /api/analysis_runs/:id/variants/:allele_id/structure/model
  #
  # Whether this candidate's variant model is ready, building, failed or not
  # asked for (VariantModel). Reads files only, so the card can poll it.
  def model
    run = find_run(params[:id])
    return render_not_found("Analysis run") unless run
    return render_not_found("Variant") unless run_variant?(run, params[:allele_id])

    render json: VariantModel.new(run, params[:allele_id]).status_json
  rescue VariantModel::Unavailable => e
    render json: { status: "unavailable", message: e.message }
  end

  # POST /api/analysis_runs/:id/variants/:allele_id/structure/model
  #
  # Queues the model (202) unless it is ready or already building. A variant
  # that cannot be modelled is a 422 naming why: not a substitution, no
  # structure, or an AlphaFold residue below pLDDT 70.
  def create_model
    run = find_run(params[:id])
    return render_not_found("Analysis run") unless run
    return render_not_found("Variant") unless run_variant?(run, params[:allele_id])

    model = VariantModel.new(run, params[:allele_id])
    state = model.enqueue!
    render json: model.status_json, status: state == :ready ? :ok : :accepted
  rescue VariantModel::Unavailable => e
    render json: { status: "unavailable", message: e.message }, status: :unprocessable_content
  rescue BioServiceClient::Error => e
    Rails.logger.warn("Variant model request failed for run #{params[:id]}: #{e.message}")
    render json: { error: "Protein structures cannot be fetched right now. Please retry in a minute." },
           status: :service_unavailable
  end

  # GET /api/analysis_runs/:id/variants/:allele_id/structure/model/:file
  #
  # wt.cif or mt.cif. Read-authorized like the run itself: unlike the public PDB
  # and AlphaFold files, a model carries this submission's variant.
  def model_file
    run = find_run(params[:id])
    return render_not_found("Analysis run") unless run
    return render_not_found("Variant") unless run_variant?(run, params[:allele_id])

    path = VariantModel.new(run, params[:allele_id]).file_path(params[:file])
    return head :not_found unless path

    response.headers["Cache-Control"] = "private, no-store"
    send_file path, type: "chemical/x-mmcif", disposition: "inline"
  rescue VariantModel::Unavailable
    head :not_found
  end

  # GET /api/analysis_runs/:id/export?table=etable2&format=tsv
  #
  # The published eTable shapes, with the reproducibility receipt attached (F10).
  # This is the artifact that makes a run publishable: a table of variants with no
  # statement of what produced it is a claim nobody can check.
  #
  # The receipt rides *inside* the JSON, and as a commented preamble on the
  # delimited formats. A separate file would be separated the first time somebody
  # emailed the table, which is exactly when it matters most.
  def export
    run = find_run(params[:id])
    return render_not_found("Analysis run") unless run

    scope = params[:scope] == "all" ? "all" : "candidates"
    return export_vcf(run, scope) if params[:format].to_s.downcase == "vcf"

    table = EtableExport.new(run, scope: scope).table(params.fetch(:table, "etable2"))
    stem = "euglid_run#{run.id}_#{table.name}"

    case params[:format].to_s.downcase.presence || "tsv"
    when "json"
      send_data JSON.pretty_generate("receipt" => table.receipt, "rows" => table.rows),
                filename: "#{stem}.json", type: "application/json"
    when "csv" then send_delimited(table, ",", stem, "csv", "text/csv")
    when "tsv" then send_delimited(table, "\t", stem, "tsv", "text/tab-separated-values")
    else
      render_error("Unsupported export format: #{params[:format]}. Use tsv, csv, json or vcf.")
    end
  rescue ArgumentError => e
    render_error(e.message)
  end

  # GET /api/analysis_runs/:id/map/manifest
  #
  # The genome CGView draws on, and the offsets that turn (contig, pos) into the
  # single absolute coordinate it plots. Same shape the legacy upload manifest
  # has, because VariantController's CoordMapper reads it by name and the whole
  # point of this endpoint is that the proven renderer needs no changes.
  def map_manifest
    run = find_run(params[:id])
    return render_not_found("Analysis run") unless run

    map = GenomeCoordinateMap.for(run.assembly_accession)
    return render_not_found("Assembly contigs") unless map.present?

    render json: map.manifest_fragment.merge(map_facets(run)).merge(
      upload_id: run.job.job_id,
      reference: run.assembly_accession,
      classifications: {
        # Counted before the classification filter, so a class the reader has
        # switched off still shows how much it is hiding.
        counts: classification_tally(run),
        order: VariantClassificationFilter::ALL,
        hidden_by_default: VariantClassificationFilter::HIDDEN_BY_DEFAULT,
        active: requested_classes
      },
      caps: { default_max: MAP_DEFAULT_MAX, range_max: MAP_RANGE_MAX },
      # The assembly's cytobands, when collected (ReferenceKaryotype), so the
      # chromosome strip under the map draws and names the same bands as the
      # reference genome's overview. Keyed by accession; contig_accessions above
      # turns a map label into one. nil leaves plain bars.
      karyotype: ReferenceKaryotype.read(run.assembly_accession)
    )
  end

  # GET /api/analysis_runs/:id/map/variants/default
  # GET /api/analysis_runs/:id/map/variants/range?absStart=&absEnd=&max=
  #
  # Columnar rather than an array of objects: 29,337 variants as JSON objects is
  # several megabytes of repeated key names, and the worker wants typed arrays it
  # can transfer without re-walking.
  def map_variants
    run = find_run(params[:id])
    return render_not_found("Analysis run") unless run

    render json: map_columns(run, bounds: absolute_bounds, limit: requested_max)
  end

  # GET /api/analysis_runs/:id/map/variants/details?positions=1,2,3
  #
  # What a click resolves to. Deliberately thin — the page already holds the full
  # evidence for a surfaced candidate, so this answers "which allele is this
  # glyph" rather than restating the annotation.
  def map_details
    run = find_run(params[:id])
    return render_not_found("Analysis run") unless run

    wanted = params[:positions].to_s.split(",").filter_map { |v| Integer(v, exception: false) }
    return render json: { variants: [] } if wanted.empty?

    render json: { variants: map_detail_rows(run, wanted.first(MAP_DETAIL_MAX)) }
  end

  # GET /api/analysis_runs/:id/map/variants/density
  #
  # Counts per fixed bin, for the zoomed-out view where individual glyphs would
  # overplot. Computed in Postgres because the alternative is shipping every
  # position to the browser to count them there.
  def map_density
    run = find_run(params[:id])
    return render_not_found("Analysis run") unless run

    map = GenomeCoordinateMap.for(run.assembly_accession)
    return render json: { bins: [], bin_size: 0, max: 0 } unless map.present?

    render json: map_density_json(run, map)
  end

  # VariantController asks for these once each on init. They belong to the legacy
  # viewer's own table and gene track, which the canonical page replaces with its
  # own — so they answer honestly rather than 404ing and tripping its error path.
  # GET /api/analysis_runs/:id/map/:scope/variants/genes
  #
  # The genes the run's variants actually land in — not the 39,018 genes GRCh38
  # has. A gene is "affected" because an annotation named it, so this reads the
  # same `gene_symbol` the table and the evidence panel read, plus the
  # `cnv_gene_symbols` list a copy-number call carries instead (the consequence
  # engine skips symbolic ALTs). Unaffected genes are simply absent.
  def map_genes
    run = find_run(params[:id])
    return render_not_found("Analysis run") unless run

    render json: { genes: affected_genes(run) }
  end

  def map_empty
    run = find_run(params[:id])
    return render_not_found("Analysis run") unless run

    render json: { rows: [], genes: [], page: 1, per: 0, filtered_total: 0 }
  end

  private

  # Resolves and authorizes in one step, so no action can acquire a run without
  # the check. An unauthorized run comes back nil and every caller then renders
  # the same "Analysis run not found" as a genuinely missing one — run ids are
  # sequential integers, so distinguishing the two would enumerate the table.
  # The annotated VCF (X7). Built in the background and kept beside the job's
  # files, so the first request answers 202 with `preparing` and queues the
  # build, and a later one sends the file. `status=1` only reports, which is
  # what the export menu polls; `index=1` sends the tabix index.
  def export_vcf(run, scope)
    export = AnnotatedVcfExport.new(run, scope: scope)
    if export.ready?
      return render(json: { status: "ready", filename: export.filename }) if params[:status].present?
      return send_file(export.index_path, filename: "#{export.filename}.tbi",
                                          type: "application/octet-stream") if params[:index].present?

      return send_file(export.path, filename: export.filename, type: "application/gzip")
    end

    state = export.enqueue!
    render json: { status: state == :ready ? "ready" : "preparing", filename: export.filename },
           status: state == :ready ? :ok : :accepted
  rescue AnnotatedVcfExport::Unavailable => e
    render json: { status: "unavailable", error: e.message }, status: :unprocessable_content
  end

  # A `#`-commented preamble, which every spreadsheet and every `read.delim` this
  # will meet treats as skippable, and which a human opening the file in a text
  # editor reads first. The alternative — a sidecar receipt file — is separated
  # from its table the first time somebody emails one of them.
  def send_delimited(table, sep, stem, extension, mime)
    preamble = JSON.pretty_generate(table.receipt).each_line.map { |l| "# #{l}" }.join
    body = +"#{preamble}\n"
    body << table.columns.join(sep) << "\n"
    table.rows.each do |row|
      body << table.columns.map { |c| escape(row[c], sep) }.join(sep) << "\n"
    end
    send_data body, filename: "#{stem}.#{extension}", type: mime
  end

  # A gene list is comma-separated and a criteria list is too, so a CSV of them
  # without quoting silently gains columns. Newlines are flattened rather than
  # quoted: nothing in these tables should contain one, and a table that grew an
  # extra row from a stray newline is worse than one that lost a line break.
  def escape(value, sep)
    text = value.to_s.tr("\r\n", "  ")
    return text unless sep == "," && (text.include?(",") || text.include?('"'))

    %("#{text.gsub('"', '""')}")
  end

  # Whether the allele is one of the run's variants; an allele from another run
  # answers as missing, like a run that is not the reader's.
  def run_variant?(run, allele_id)
    RunVariant.exists?(analysis_run_id: run.id, allele_id: allele_id.to_i)
  end

  def find_run(id)
    run = AnalysisRun.find_by(id: id)
    return unless authorized_for_job?(run&.job)

    protect_job_response!
    run
  end

  def run_json(run)
    {
      id: run.id,
      job_id: run.job.job_id,
      research_use_notice: VariantResearchUse::HUMAN,
      assembly_accession: run.assembly_accession,
      annotation_provider: run.annotation_provider,
      study_design: run.study_design,
      joint_called: run.joint_called,
      variant_caller: run.variant_caller,
      pipeline_version: run.pipeline_version,
      normalization_status: run.normalization_status,
      tool_versions: run.tool_versions,
      created_at: run.created_at&.iso8601,
      records: {
        in: run.records_in, loaded: run.records_loaded, rejected: run.records_rejected
      },
      counts: {
        variants: run.run_variants.count,
        surfaced: run.run_variants.surfaced.count
      },
      capabilities: run.capabilities,
      # What the submitter said the patient has. Part of the receipt: PP4 and
      # ClinGen section 5 are answers *about these terms*, and a reader who cannot
      # see them cannot check either one.
      phenotype: phenotype_json(run),
      samples: run.samples.order(:ordinal).map { |s| sample_json(s) },
      inheritance: inheritance_tally(run),
      passes: run.analysis_passes.includes(:filter_set).map { |p| pass_json(p) }
    }
  end

  # Names alongside ids, because HP:0011097 tells a reader nothing. An unloaded
  # ontology yields the ids with no names rather than an empty list — the terms
  # were still recorded and still drove the scoring.
  def phenotype_json(run)
    terms = run.phenotype_terms.to_a
    return { terms: [] } if terms.empty?

    names = ReferenceTerm.where(ontology: PhenotypeMatch::ONTOLOGY, term_id: terms)
                         .pluck(:term_id, :name).to_h
    { terms: terms.map { |id| { term_id: id, name: names[id] } } }
  end

  # What *this caller* may do, kept out of run_json because that is the
  # reproducibility receipt: two people fetching the same run must get the same
  # receipt, and a key that changes with who is asking does not belong in it.
  def viewer_json
    return { can_assess: false } unless current_user&.reviewer?

    # The evidence-code vocabulary rides along so the panel never has to hold its
    # own copy — see AcmgCombiner.vocabulary. Sent only to the people who can use
    # it, which also keeps it off the response every other reader gets.
    { can_assess: true, acmg_vocabulary: AcmgCombiner.vocabulary,
      classifications: VariantAssessment::CLASSIFICATIONS }
  end

  def sample_json(sample)
    {
      name: sample.name, ordinal: sample.ordinal, pedigree_role: sample.pedigree_role,
      family_id: sample.family_id, sex: sample.sex, affected: sample.affected
    }
  end

  # Labels actually written, with counts. Absent labels are omitted rather than
  # zero-filled: a design that cannot support de novo should show no de novo key,
  # not "de_novo: 0", which reads as "we looked and found none".
  def inheritance_tally(run)
    run.run_variants.where.not(inheritance: nil).group(:inheritance).count
  end

  # `variant_count` is NULL when a pass could not be evaluated — the run lacked a
  # field or a sample role the definition referenced. That is reported as
  # evaluated:false plus the missing identifiers, never as a zero count.
  def pass_json(pass)
    fs = pass.filter_set
    {
      ordinal: pass.ordinal,
      label: pass.label,
      # A run holding copy-number calls runs two cascades side by side, and
      # their ordinals overlap: `pass=2` names a pass only with its template,
      # which the request sends back as `template` (pass_template).
      template: pass.template,
      kind: FilterTemplates.cnv?(pass.template) ? "copy_number" : "sequence",
      evaluated: !pass.variant_count.nil?,
      variant_count: pass.variant_count,
      new_variant_count: pass.new_variant_count,
      unavailable_fields: pass.unavailable_fields,
      evaluated_at: pass.evaluated_at&.iso8601,
      filter_set: {
        name: fs.name, version: fs.version, definition_hash: fs.definition_hash
      }
    }
  end

  # The rows' JSON is VariantRows', which the case reports also read, so a
  # variant reads the same in a report as in the table.
  def variants_json(run, rows) = VariantRows.json(run, rows)

  # Absolute-coordinate bounds from the request, or nil for "the whole genome".
  def absolute_bounds
    from = Integer(params[:absStart], exception: false)
    to = Integer(params[:absEnd], exception: false)
    return nil unless from && to && to >= from

    [ from, to ]
  end

  # What the whole run contains, for the map's filter controls. On a 5.3M-variant
  # run the two DISTINCTs are ~9 seconds, and the reader pays them on every page
  # load for something that cannot change once the run is finished. Cached under
  # the run id for a completed run; recomputed each time for one still being
  # written, because a partial answer cached forever is worse than a slow one.
  # Legend counts. Narrowed by scope/pass/inheritance but NOT by the
  # classification filter itself — the legend has to keep reporting the size of
  # what it is hiding, or switching a class off makes its own count vanish.
  def classification_tally(run)
    base = map_scope(run)
    base = base.in_pass(params[:pass].to_i, pass_template(run)) if params[:pass].present?
    base = base.where(inheritance: params[:inheritance]) if params[:inheritance].present?
    # Narrowed by search, panel and phenotype like every other view. Leaving them
    # out would report the legend of the whole run beside a searched table, so a
    # reader would see "pathogenic 4" over a list that holds none of them.
    base, = apply_candidate_filters(base, run)

    compute = -> { VariantClassificationFilter.tally(base, run) }
    return compute.call unless run.job&.status == "completed"
    # A free-text search is not cached. Its result set is small by construction —
    # it is a narrowing of the candidates — so the tally is cheap, and caching it
    # would mint one entry per distinct string a reader ever types for a value
    # nobody asks for twice.
    return compute.call if params[:q].present?

    # The resolved template, not the requested one: `pass=2` means different rows
    # in the sequence and copy-number cascades, and a key that omitted it would
    # serve one cascade's tally for the other.
    key = [ "analysis_run_class_tally", VariantClassificationFilter::LOGIC_VERSION,
            run.id, map_scope_key,
            params[:pass].presence, (pass_template(run) if params[:pass].present?),
            params[:inheritance].presence,
            params[:gene_panel].presence, params[:phenotype].presence,
            run.updated_at.to_i ]
    Rails.cache.fetch(key) { compute.call }
  end

  def map_facets(run)
    compute = lambda do
      {
        total_variant_count: run.run_variants.count,
        filters: {
          types_present: run.alleles.distinct.pluck(:variant_class).compact.sort,
          chromosomes_present: run.alleles.distinct.pluck(:chrom_label).compact,
          has_qual: true
        }
      }
    end
    return compute.call unless run.job&.status == "completed"

    Rails.cache.fetch([ "analysis_run_map_facets", run.id, run.updated_at.to_i ]) { compute.call }
  end

  # Symbols first, then one lookup for their coordinates. Going the other way —
  # every gene joined against every annotation — is a scan of both tables.
  def affected_genes(run)
    compute = -> { gene_rows(affected_symbols(run)) }
    return compute.call unless run.job&.status == "completed"
    # Same reasoning as the tally: a searched gene list is small and its key would
    # be unique per query string.
    return compute.call if params[:q].present?

    Rails.cache.fetch([ "analysis_run_map_genes", VariantClassificationFilter::LOGIC_VERSION,
                        run.id, filter_cache_key(run), run.updated_at.to_i ]) { compute.call }
  end

  def affected_symbols(run)
    # The symbols may live in the run's base snapshot (RunPayloads).
    based = RunPayloads.base_snapshot(run).present?
    gene = RunPayloads.field_sql("aa", ("aab" if based), "'gene_symbol'")
    cnv_genes = RunPayloads.field_sql("aa", ("aab" if based), "'cnv_gene_symbols'")
    sql = <<~SQL
      SELECT DISTINCT btrim(sym) AS symbol
        FROM run_variants rv
        LEFT JOIN allele_annotations aa
          ON aa.allele_id = rv.allele_id AND aa.analysis_run_id = rv.analysis_run_id
        #{based ? RunPayloads.base_join_template('aab', 'rv.allele_id') : ''}
       CROSS JOIN LATERAL unnest(string_to_array(
               concat_ws(';', #{gene}, #{cnv_genes}), ';'
             )) AS sym
       WHERE rv.id IN (:visible)
         AND btrim(sym) <> ''
    SQL
    visible = filtered_scope(run).select(:id)
    ActiveRecord::Base.connection.select_values(
      ApplicationRecord.sanitize_sql_array([ sql, { run_id: run.id, visible: visible, **RunPayloads.base_binds(run) } ])
    )
  end

  def gene_rows(symbols)
    return [] if symbols.empty?

    Gene.where(symbol: symbols, chromosome_accession: Grch38Contigs::ACCESSIONS.to_a)
        .where.not(start: nil).where.not(stop: nil)
        .pluck(:symbol, :chromosome_accession, :start, :stop, :orientation, :gene_type, :gene_id)
        .map do |symbol, accession, start, stop, orientation, gene_type, gene_id|
          { symbol: symbol, gene_id: gene_id, biotype: gene_type,
            chrom: Grch38Contigs::ACCESSION_TO_LABEL[accession],
            chromosome_accession: accession,
            start: start, stop: stop, strand: orientation == "minus" ? -1 : 1 }
        end
  end

  def map_scope_key = params[:scope] == "all" ? "all" : "candidates"

  # Everything that narrows the set, so a cached answer is never served across
  # two different filter states. The resolved template, as in the class tally:
  # `pass=1` is a different pass in the sequence and copy-number cascades.
  def filter_cache_key(run)
    [ map_scope_key, params[:pass].presence, (pass_template(run) if params[:pass].present?),
      params[:inheritance].presence,
      params[:gene_panel].presence, params[:phenotype].presence,
      requested_classes.sort.join("|") ].join(":")
  end

  def requested_max
    (Integer(params[:max], exception: false) || MAP_DEFAULT_MAX).clamp(1, MAP_RANGE_MAX)
  end

  # `scope=all` mirrors the table's own control, so the map and the table below it
  # never show different sets of variants.
  def map_scope(run)
    params[:scope] == "all" ? run.run_variants : run.run_variants.surfaced
  end

  # Which cascade a `pass=` parameter is counting within.
  #
  # `first_pass_ordinal` is per cascade, so a pass number means nothing without
  # one. Resolved rather than demanded, because most runs carry a single cascade
  # and asking every caller to name it would be noise; but the resolution is
  # ordered so it can never quietly mix two:
  #
  #   1. what the caller asked for, if the run actually ran it
  #   2. the run's only cascade, when there is only one
  #   3. the sequence cascade, when a run has both — the map and the table are
  #      showing sequence variants, and a copy-number pass ordinal counts rows
  #      that are not on screen
  def pass_template(run)
    # `reorder(nil)` because the association is ordered by ordinal, and PostgreSQL
    # will not accept an ORDER BY column that is not in a SELECT DISTINCT list.
    templates = run.analysis_passes.reorder(nil).distinct.pluck(:template).compact
    requested = params[:template].presence
    return requested if requested && templates.include?(requested)
    return templates.first if templates.size <= 1

    templates.find { |t| !FilterTemplates.cnv?(t) } || templates.first
  end

  # Every filter the reader can set, applied identically wherever variants are
  # counted or drawn. The map and the table read this same method so a filter
  # cannot narrow one view and leave the other showing a different population.
  def filtered_scope(run) = narrowed_scope(run).scope

  # The same narrowing, carrying what it could not consult.
  #
  # Split from `filtered_scope` because the three new narrowings can each fail to
  # be evaluable — an unbuilt panel, a run with no gene evidence, a phenotype
  # nobody recorded — and the *table* has to report that while the map only needs
  # the rows. Memoized per request so the search predicate is composed once for
  # every caller rather than once per view.
  def narrowed_scope(run)
    @narrowed_scope ||= begin
      scope = map_scope(run)
      scope = scope.where(allele_id: requested_allele_ids) if params[:allele_ids].present?
      scope = scope.in_pass(params[:pass].to_i, pass_template(run)) if params[:pass].present?
      scope = scope.where(inheritance: params[:inheritance]) if params[:inheritance].present?
      scope, unavailable, applied = apply_candidate_filters(scope, run)
      NarrowedScope.new(
        scope: VariantClassificationFilter.apply(scope, run, requested_classes),
        unavailable: unavailable, applied: applied
      )
    end
  end

  NarrowedScope = Data.define(:scope, :unavailable, :applied)

  # Search, panel and phenotype, accumulating what each could not consult. They are
  # conjunctive, so the order is free; they run cheapest-first — the panel and
  # phenotype tests are indexed set membership, the keyword search is a scan of the
  # candidates' payloads.
  #
  # `unavailable` is unioned rather than short-circuited: a request naming an
  # unbuilt panel *and* searching a run with no gene evidence has two things wrong
  # with it, and reporting only the first sends the reader back for a second round.
  CANDIDATE_FILTERS = {
    gene_panel: ->(scope, run, params) { CandidateFilter.gene_panel(scope, run, params[:gene_panel]) },
    phenotype:  ->(scope, run, params) { CandidateFilter.phenotype(scope, run, params[:phenotype]) },
    search:     ->(scope, run, params) { CandidateFilter.search(scope, run, params[:q]) }
  }.freeze

  def apply_candidate_filters(scope, run)
    unavailable = []
    applied = []

    CANDIDATE_FILTERS.each do |name, filter|
      result = filter.call(scope, run, params)
      scope = result.scope
      unavailable |= result.unavailable
      applied << name if result.applied
    end

    [ scope, unavailable, applied ]
  end


  # What the reader asked of the evidence, and what this run could answer. Sent
  # even when nothing was searched, so a client never has to infer from an absent
  # key whether a narrowing ran and matched nothing or never ran at all.
  def search_json(run, narrowed)
    {
      query: params[:q].to_s.strip.presence,
      gene_panel: params[:gene_panel].presence,
      phenotype: params[:phenotype].presence,
      applied: narrowed.applied,
      unavailable_fields: narrowed.unavailable,
      # The fields a keyword can actually match on *this* run, so the UI can say
      # what it searches rather than leaving a reader to guess why a term found
      # nothing. Empty means the run carries no searchable annotation at all.
      searchable_fields: CandidateFilter::SEARCH_FIELDS.keys & Array(run.available_fields)
    }
  end

  # Bounded by the page size: this answers "show me this one variant", not
  # "hand me the run in one request".
  def requested_allele_ids
    params[:allele_ids].to_s.split(",").filter_map { |v| Integer(v, exception: false) }.first(MAX_PER_PAGE)
  end

  def requested_classes
    @requested_classes ||= VariantClassificationFilter.requested(params[:classes])
  end

  def map_columns(run, bounds:, limit:)
    map = GenomeCoordinateMap.for(run.assembly_accession)
    return { count: 0, columns: empty_columns } unless map.present?

    rows = map_rows(run, map, bounds, limit)
    columns = empty_columns
    rows.each do |row|
      columns[:abs_pos] << row[:abs_pos]
      columns[:abs_end] << row[:abs_end]
      columns[:type] << row[:type]
      columns[:id] << row[:id]
      columns[:ref] << row[:ref]
      columns[:alt] << row[:alt]
      columns[:suggested_classification] << row[:suggested]
      columns[:clinvar_significance] << row[:clinvar]
      columns[:gene] << row[:gene]
      columns[:effect] << row[:effect]
      columns[:inheritance] << row[:inheritance]
    end
    { count: rows.size, columns: columns }
  end

  def empty_columns
    { abs_pos: [], abs_end: [], type: [], id: [], ref: [], alt: [],
      suggested_classification: [], clinvar_significance: [],
      gene: [], effect: [], inheritance: [] }
  end

  # What a hover names before a click: the gene and the consequence, read from
  # the same payload fields as the table's Gene and Consequence columns
  # (candidateEvidence.js geneCell and consequenceLabel).
  def map_gene(payload)
    raw = MAP_GENE_FIELDS.lazy.map { |field| payload[field] }.find(&:present?)
    genes = Array(raw).flat_map { |value| value.to_s.split(/[;,]/) }.map(&:strip).reject(&:empty?).uniq
    return nil if genes.empty?
    return genes.join(", ") if genes.size <= MAP_GENE_LIMIT

    "#{genes.first(MAP_GENE_LIMIT).join(', ')} +#{genes.size - MAP_GENE_LIMIT} more"
  end

  def map_effect(payload)
    if payload["cnv_kind"].present?
      count = payload["cnv_gene_count"]
      return count.nil? ? "copy number" : "#{count} gene#{'s' unless count == 1}"
    end
    (payload["effect"] || payload["typeseq"]).presence&.to_s
  end

  # One pass over the scope, resolving each allele to an absolute coordinate and
  # the classification that colours it. The suggested class comes from whichever
  # framework applies — ACMG for a sequence variant, ClinGen for a copy-number
  # call — so the colour on the map means what the badge in the table means.
  def map_rows(run, map, bounds, limit)
    scope = filtered_scope(run).joins(:allele)
    scope = scope.where(allele_id: alleles_within(map, bounds)) if bounds

    records = scope.limit(limit).pluck(
      "run_variants.allele_id", "alleles.chromosome_accession", "alleles.pos",
      "alleles.end_pos", "alleles.ref", "alleles.alt", "alleles.variant_class",
      "run_variants.inheritance"
    )
    payloads = map_payloads(run, records.map(&:first))

    records.filter_map do |allele_id, accession, pos, end_pos, ref, alt, klass, inheritance|
      abs = map.absolute(accession, pos)
      next unless abs

      payload = payloads[allele_id] || {}
      {
        abs_pos: abs, abs_end: map.absolute(accession, end_pos || pos) || abs,
        type: GLYPH_TYPE.fetch(klass, 7), id: allele_id,
        ref: ref.to_s.first(20), alt: alt.to_s.first(20),
        suggested: payload["acmg_classification"] || payload["cnv_classification"],
        clinvar: payload["clinvar_clnsig"],
        gene: map_gene(payload), effect: map_effect(payload), inheritance: inheritance
      }
    end
  end

  # Absolute bounds are a genome-wide interval that may span contigs, so it is
  # resolved back into per-contig position ranges rather than compared directly.
  def alleles_within(map, bounds)
    from, to = bounds
    clauses = map.contigs.filter_map do |contig|
      last = contig.abs_start + contig.length - 1
      next if last < from || contig.abs_start > to

      [ contig.accession,
        [ from - contig.abs_start + 1, 1 ].max,
        [ to - contig.abs_start + 1, contig.length ].min ]
    end
    return Allele.none if clauses.empty?

    clauses.reduce(Allele.none) do |relation, (accession, low, high)|
      relation.or(Allele.where(chromosome_accession: accession, pos: low..high))
    end.select(:id)
  end

  def map_payloads(run, allele_ids)
    return {} if allele_ids.empty?

    RunPayloads.fetch(run, allele_ids, source_key: payload_source_key(run))
  end

  def payload_source_key(run) = VariantRows.payload_source_key(run)

  def map_detail_rows(run, positions)
    map = GenomeCoordinateMap.for(run.assembly_accession)
    return [] unless map.present?

    rows = map_rows(run, map, [ positions.min, positions.max ], MAP_DETAIL_MAX * 4)
    wanted = positions.to_set
    rows.select { |row| wanted.include?(row[:abs_pos]) }
  end

  # Fixed-width bins across the whole genome. The bin index is arithmetic on the
  # absolute coordinate, which Postgres can do in the same pass that reads the
  # positions — the alternative ships every position to the browser to count.
  def map_density_json(run, map)
    size = [ (map.genome_length / DENSITY_BINS.to_f).ceil, 1 ].max
    counts = Hash.new(0)
    filtered_scope(run).joins(:allele)
                       .pluck("alleles.chromosome_accession", "alleles.pos")
                  .each do |accession, pos|
      abs = map.absolute(accession, pos)
      counts[(abs - 1) / size] += 1 if abs
    end
    bins = counts.sort.map { |index, count| { start: index * size + 1, count: count } }
    { bins: bins, bin_size: size, max: counts.values.max || 0 }
  end
end
