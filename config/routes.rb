require "sidekiq/web"

Rails.application.routes.draw do
  devise_for :users
  # Define your application routes per the DSL in https://guides.rubyonrails.org/routing.html

  # Reveal health status on /up that returns 200 if the app boots with no exceptions, otherwise 500.
  # Can be used by load balancers and uptime monitors to verify that the app is live.
  get "up" => "rails/health#show", as: :rails_health_check

  # Render dynamic PWA files from app/views/pwa/* (remember to link manifest in application.html.erb)
  # get "manifest" => "rails/pwa#manifest", as: :pwa_manifest
  # get "service-worker" => "rails/pwa#service_worker", as: :pwa_service_worker

  # Defines the root path route ("/")
  # root "posts#index"

  root "pages#home"

  # Static pages
  get "annotate", to: "pages#annotate"
  # EUGLID Variants (X10): the human and other-eukaryote VCF workbenches, on
  # their own page. /variants/:job_id below is a result, not this.
  get "variants", to: "pages#variants", as: :variants_home
  get "tutorial", to: "pages#tutorial"
  get "tutorial/genomes", to: "pages#genome_tutorial", as: :genome_tutorial
  get "tutorial/variants", to: "pages#variant_tutorial", as: :variant_tutorial
  get "contact", to: "pages#contact"
  get "citations", to: "pages#citations"
  get "validation", to: "pages#validation"
  # Your own submissions. Scoped per browser (claim cookie) or per account — see
  # JobAuthorization; never by client IP, which would be a shared list.
  get "submissions", to: "pages#submissions"
  get "privacy", to: "pages#privacy"
  get "license", to: "pages#license"
  # An older copy of the human VCF form; nothing links to it, but bookmarks may.
  get "compare-vcf", to: redirect("/variants?tab=vcf", status: 301)

  # Explicitly published, read-only completed examples. These routes reuse one
  # stored result each; they never upload or clone the bundled source files.
  get "examples/fasta/results", to: "example_results#show", defaults: { kind: "fasta" }
  get "examples/vcf/results",   to: "example_results#show", defaults: { kind: "vcf" }
  get "examples/eukaryote_vcf/results", to: "example_results#show", defaults: { kind: "eukaryote_vcf" }

  # Genome viewer. The accession constraint accepts dots (e.g. GCF_000146045.2)
  # because Rails otherwise treats '.' as a format separator and would strip
  # the version suffix.
  get "genome/:accession", to: "genomes#show", as: :genome,
      constraints: { accession: %r{[^/]+} }
  get "genome/:accession/metabolites",
    to: "genomes#metabolites",
    as: :genome_metabolites,
    constraints: { accession: %r{[^/]+} }
  get "results/:job_id", to: "results#show", as: :results
  get "variants/:job_id", to: "variants#show", as: :variant

  # A job's ordinary URLs stay private. Owners explicitly mint or revoke one
  # read-only capability link; opening it hands off to an encrypted browser
  # cookie so the token disappears before the result viewer loads.
  # The Contact page's form (FeedbackMessagesController).
  post   "feedback",           to: "feedback_messages#create", as: :feedback

  get    "jobs/:job_id/share", to: "job_shares#show",    as: :job_share
  post   "jobs/:job_id/share", to: "job_shares#create"
  delete "jobs/:job_id/share", to: "job_shares#destroy"
  get    "share",              to: "shared_jobs#show",   as: :shared_job
  post   "share/access",       to: "shared_jobs#access", as: :shared_job_access

  # The submitter's own link back to an anonymous submission, shown from the
  # moment it is submitted (JobPrivateLink). Same fragment-to-cookie handoff.
  get  "jobs/:job_id/private_link", to: "private_links#show", as: :job_private_link
  get  "open",                      to: "private_links#open", as: :open_submission
  post "open/access",               to: "private_links#access", as: :open_submission_access

  # Comparative genome results page. The pair_id is "ACC_A-ACC_B"; the
  # constraint is required because accessions contain dots that Rails would
  # otherwise treat as a format separator. The controller canonicalises by
  # lex-sorting and redirects to the canonical URL.
  get "compare/:pair_id", to: "comparative#show", as: :comparative,
      constraints: { pair_id: %r{[^/]+} }

  # Job tracking page
  get    "jobs/:job_id", to: "jobs#show", as: :job_status
  delete "jobs/:job_id", to: "jobs#destroy"

  # Admin-only tooling. The lambda restricts these mounts to signed-in users
  # whose `admin` flag is set; everyone else gets a 404 from the route matcher.
  admin_only = ->(user) { user.admin? }

  # Admin
  get  "admin/jobs",              to: "admin/jobs#index"
  post "admin/jobs/clear_queued", to: "admin/jobs#clear_queued"

  authenticate :user, admin_only do
    # Sidekiq Web UI: live queues, retries, scheduled, dead set, busy workers.
    mount Sidekiq::Web, at: "/sidekiq"

    # Blazer dashboards / saved queries (read-only SQL UI used as the admin DB viewer).
    mount Blazer::Engine, at: "blazer"
  end

  # JSON API
  namespace :api do
    namespace :reference do
      namespace :v1 do
        get "diseases/:mondo_id", to: "diseases#show", format: false
        get "diseases/:mondo_id/:collection", to: "diseases#show", format: false
      end
    end
    get "health", to: "health#show"
    # Genome lookup
    get "genomes",                    to: "genomes#index"
    get "genomes/autocomplete",       to: "genomes#autocomplete"
    get "genomes/lookup/:accession",  to: "genomes#lookup",
        constraints: { accession: %r{[^/]+} }
    # The phenotype picker's term search (F9/E3). Public: it reads the loaded
    # ontology, never anybody's submission.
    get "hpo/search",                 to: "hpo#search"
    # Which filter cascades a submitter may choose (F4). Public for the same
    # reason as the HPO search: it describes the pipeline, not anybody's data.
    get "filter_templates",           to: "filter_templates#index"
    # Which gene panels the candidate list can be narrowed by. Public for the same
    # reason again — a panel is a set of gene symbols and a recipe.
    get "gene_panels",                to: "gene_panels#index"
    get "genomes/taxonomy/browse",    to: "genomes#browse_taxonomy"
    get "genomes/taxonomy/tree",      to: "genomes#taxonomy_tree"
    # Species cards for the taxonomy tree (SpeciesProfile): text and a freely
    # licensed image, both served from here.
    get "species_cards",              to: "species_cards#show"
    get "species_cards/:id/image",    to: "species_cards#image", as: :species_card_image
    get "genomes/taxonomy/search",    to: "genomes#search_taxonomy"
    # Comparative genome cache (precomputed cgview-comparative-v1 JSON).
    get "comparative/:pair_id",          to: "comparative#show",
        constraints: { pair_id: %r{[^/]+} }
    get "comparative/:pair_id/metadata", to: "comparative#metadata",
        constraints: { pair_id: %r{[^/]+} }
    # Jobs
    resources :jobs, only: [ :index, :show, :create ] do
      member do
        # Discard a submission and its upload.
        post "cancel", to: "jobs#cancel"
      end
      collection do
        post "reference",    to: "jobs#create_reference"
        post "file",         to: "jobs#create_file"
        post "eukaryote_vcf", to: "jobs#create_eukaryote_file"
        # Declared on the collection so it is matched before jobs#show, which
        # would otherwise resolve /api/jobs/mine as a job whose id is "mine".
        get    "mine", to: "jobs#mine"
        delete "mine", to: "jobs#forget"
      end
    end
    get "variant_references", to: "eukaryote_variants#references"
    # C6: whether a genome has an other-eukaryote variant bundle.
    get "genomes/:accession/variant_bundle", to: "eukaryote_variants#bundle_status",
        constraints: { accession: %r{[^/]+} }
    scope "eukaryote_variants/:job_id", controller: :eukaryote_variants do
      get "genome_map", action: :genome_map
      # The CGView map. Same path set as /api/analysis_runs/:id/map/*, because
      # VariantFetcher appends these suffixes by name.
      scope "map" do
        get "manifest",         action: :map_manifest
        get "variants/default", action: :map_variants
        get "variants/range",   action: :map_variants
        get "variants/density", action: :map_density
        get "variants/genes",   action: :map_genes
        get "variants/details", action: :map_empty
        get "variants/table",   action: :map_empty
      end
      get "/", action: :show
      get "page", action: :page
      get "detail/:ordinal", action: :detail
      get "position/:ordinal", action: :position
      get "density", action: :density
      get "download", action: :download
      post "selections", action: :create_selection
      get "selections/:selection_id", action: :selection
      post "selections/:selection_id/export", action: :export_selection
    end

    # Canonical variant schema: run capabilities, the filter-pass receipt, and the
    # candidates the cascade surfaced. Distinct from the legacy ClinVar-matched
    # /api/uploads/:job_id/variants/* endpoints below — see docs/VARIANT_PIPELINE.md.
    # The run's research report (docs/VARIANT_PIPELINE.md, "Case reports"): one
    # report per run, its versions drafted, submitted, then approved or returned.
    # No destroy: an approved version is replaced by the next, never removed.
    scope "analysis_runs/:analysis_run_id/report", controller: "case_reports", as: "analysis_run_report" do
      get "", action: :show
      post "versions", action: :create, as: :versions
      patch "versions/:number", action: :update, as: :version
      post "versions/:number/submit", action: :submit, as: :version_submit
      post "versions/:number/approve", action: :approve, as: :version_approve
      post "versions/:number/return", action: :return_version, as: :version_return
      get "versions/:number/preview", action: :preview, as: :version_preview
      get "versions/:number/pdf", action: :pdf, as: :version_pdf
    end
    resources :analysis_runs, only: [ :show ] do
      # The reviewer's own ACMG call (F7). Nested rather than a member route so
      # the run arrives as :analysis_run_id — an assessment belongs to a run, and
      # reading it out of :id would make the controller's guard look like it was
      # checking the assessment's own id.
      #
      # No :update and no :destroy, deliberately: the supersedes chain is the
      # edit mechanism, and a route that could rewrite a recorded classification
      # in place would destroy the only reason to keep the chain.
      resources :assessments, only: [ :index, :create ],
                controller: "variant_assessments" do
        collection do
          post "preview"
          # The same allele's live assessments in the viewer's other runs.
          get "elsewhere"
        end
      end
      member do
        get "variants"
        # Where one variant falls in that list, for the page to open the list at
        # it and step on from it.
        get "variants/position", action: :variant_position
        # The other strong candidates, for the evidence panel's "Is this the cause?"
        get "leading_candidates"
        # What ClinVar says now about the run's candidates, against annotation.
        get "clinvar_changes"
        # Reference bases in the reviewer's reads' own build, for the read view
        # to decode a CRAM and find mismatches (ReadReference).
        get "reads/reference", to: "read_references#show"
        # The PDB and AlphaFold DB structures that show one candidate's residue.
        get "variants/:allele_id/structure", to: "analysis_runs#structure",
            constraints: { allele_id: /\d+/ }
        # The reference and altered bases and protein (VariantSequenceChange).
        get "variants/:allele_id/sequence", to: "analysis_runs#sequence",
            constraints: { allele_id: /\d+/ }
        # The candidate's missense substitution, modelled on demand (VariantModel):
        # GET reports, POST queues, and the files are the run's, not public.
        get  "variants/:allele_id/structure/model", to: "analysis_runs#model",
             constraints: { allele_id: /\d+/ }
        post "variants/:allele_id/structure/model", to: "analysis_runs#create_model",
             constraints: { allele_id: /\d+/ }
        get  "variants/:allele_id/structure/model/:file", to: "analysis_runs#model_file", format: false,
             constraints: { allele_id: /\d+/, file: /wt\.cif|mt\.cif/ }
        # The published eTable shapes with the reproducibility receipt (F10).
        # `format` is a query parameter rather than a path extension because Rails
        # would otherwise strip `.tsv` as a response format before the action saw it.
        get "export"
        # The genome map. Paths mirror the legacy /api/uploads/:job_id/variants/*
        # set exactly, because VariantFetcher builds them by name and the point of
        # serving them from the canonical run is that the renderer needs no
        # changes to draw it.
        get "map/manifest",          to: "analysis_runs#map_manifest"
        get "map/variants/default",  to: "analysis_runs#map_variants"
        get "map/variants/range",    to: "analysis_runs#map_variants"
        get "map/variants/details",  to: "analysis_runs#map_details"
        get "map/variants/density",  to: "analysis_runs#map_density"
        get "map/variants/table",    to: "analysis_runs#map_empty"
        get "map/variants/genes",    to: "analysis_runs#map_genes"
        # The same set again under a scope segment. VariantFetcher builds its
        # paths by appending fixed suffixes to one base URL, so the scope cannot
        # ride along as a query parameter — it has to be in the base. Rails puts
        # the segment into params[:scope], which is where map_scope already looks.
        scope_only = { scope: /candidates|all/ }
        get "map/:scope/manifest",          to: "analysis_runs#map_manifest",  constraints: scope_only
        get "map/:scope/variants/default",  to: "analysis_runs#map_variants",  constraints: scope_only
        get "map/:scope/variants/range",    to: "analysis_runs#map_variants",  constraints: scope_only
        get "map/:scope/variants/details",  to: "analysis_runs#map_details",   constraints: scope_only
        get "map/:scope/variants/density",  to: "analysis_runs#map_density",   constraints: scope_only
        get "map/:scope/variants/table",    to: "analysis_runs#map_empty",     constraints: scope_only
        get "map/:scope/variants/genes",    to: "analysis_runs#map_genes",     constraints: scope_only
      end
    end
    # A submitter holds a job_id, not a run id — the entry point from an upload.
    get "jobs/:job_id/analysis_run", to: "analysis_runs#show_for_job"
    # Genome data
    get "genome",                    to: "genomes#genome_data"
    get "fastaGenome",               to: "genomes#fasta_genome"
    get "results/:job_id",           to: "results#data"
    get "variant/:job_id",           to: "variants#data"
    get "visibleRange",              to: "genomes#visible_range"
    get "geneAnnotation",            to: "genomes#gene_annotation"
    get "similarity/:accession/matches", to: "similarities#matches", constraints: { accession: %r{[^/]+} }
    get "similarity/:accession/matches/:id", to: "similarities#match", constraints: { accession: %r{[^/]+} }
    get "similarity/:accession",     to: "similarities#show",
        constraints: { accession: %r{[^/]+} }
    get "genomes/:accession/regulatory_interactions",
        to: "genomes#regulatory_interactions",
        constraints: { accession: %r{[^/]+} }
    get "genomes/:accession/regulatory_summary",
        to: "genomes#regulatory_summary",
        constraints: { accession: %r{[^/]+} }
    get "genomes/:accession/regulatory_gene",
        to: "genomes#regulatory_gene",
        constraints: { accession: %r{[^/]+} }
    get "genomes/:accession/regulatory_elements",
        to: "genomes#regulatory_elements",
        constraints: { accession: %r{[^/]+} }
    # Known human variation for the GRCh38 reference map (X9).
    get "genomes/:accession/known_variants", to: "genomes#known_variants",
        constraints: { accession: %r{[^/]+} }
    get "genomes/:accession/gene_constraint", to: "genomes#gene_constraint",
        constraints: { accession: %r{[^/]+} }
    # A reference gene's protein structures, whole, for the genome viewer's gene
    # card (GeneProteinStructure). Not "gene_structures", which is exon/intron.
    get "genes/:id/protein_structure", to: "gene_protein_structures#show", constraints: { id: /\d+/ }
    # Public protein structure files the bioservice cached (PDB, AlphaFold DB),
    # served from this origin so a browser never contacts EBI. Every segment is
    # bounded here; the IDs are the cache's own directory names.
    get "structures/:source/:model/:file", to: "structures#show", format: false,
        constraints: { source: /pdb|afdb/, model: /[A-Za-z0-9][A-Za-z0-9_-]{0,63}/,
                       file: /entry\.cif|model\.cif|pae\.json/ }
    # Exon/intron structure for one visible window. Kept out of the monolithic
    # CGView JSON on purpose: human already ships a 27 MB payload at gene
    # granularity, and exon detail is sub-pixel until the map is zoomed in.
    get "genomes/:accession/gene_structures",
        to: "genomes#gene_structures",
        constraints: { accession: %r{[^/]+} }
    # One gene's genomic span split into exon/intron segments. Served on demand
    # because it needs a faidx read against the reference FASTA; the gene card
    # asks for it only when expanded.
    get "genomes/:accession/gene_sequence",
        to: "genomes#gene_sequence",
        constraints: { accession: %r{[^/]+} }
    # Exact identifier lookups (synonyms, isoform and UniProt accessions) for
    # the map's search box; symbols and descriptions are searched in the page.
    get "genomes/:accession/gene_search",
        to: "genomes#gene_search",
        constraints: { accession: %r{[^/]+} }
    # The species' metabolome: a page at a time for the genome page's table,
    # and whole as a TSV. A path of its own rather than `.tsv`, which the dotted
    # accession constraint would swallow.
    get "genomes/:accession/metabolites",
        to: "genomes#metabolites",
        constraints: { accession: %r{[^/]+} }
    get "genomes/:accession/metabolites/download",
        to: "genomes#metabolites_download",
        constraints: { accession: %r{[^/]+} }
    # VCF variant endpoints
    scope "uploads/:job_id" do
      get "manifest",          to: "variants#manifest"
      get "variants/default",  to: "variants#default_subset"
      get "variants/range",    to: "variants#range"
      get "variants/details",  to: "variants#details"
      get "variants/sequence", to: "variants#sequence"
      get "variants/density",  to: "variants#density"
      get "variants/table",    to: "variants#table"
      get "variants/export",   to: "variants#export"
      get "variants/genes",    to: "variants#genes"
      # Per-submission upload-vs-reference comparison (Track A). Served by
      # Api::SubmissionsController from the job's upload dir.
      get "comparison",          to: "submissions#comparison"
      get "comparison/metadata", to: "submissions#comparison_metadata"
      get "assembly-report", to: "submissions#assembly_report"
      get "submission-map",  to: "submissions#submission_map"
      get "artifacts/:artifact", to: "submissions#download", constraints: { artifact: /[^\/]+/ }, format: false
      get "genes",               to: "submissions#genes"
      get "helixer",             to: "submissions#helixer"
      get "helixer-map",         to: "submissions#helixer_map"
    end

    # Internal API: called by the FastAPI bioservice only (shared-secret auth).
    namespace :internal do
      patch "jobs/:job_id/progress",          to: "jobs#progress"

      get  "genomes/references",              to: "genomes#references"
      get  "genomes/:accession",              to: "genomes#show", constraints: { accession: %r{[^/]+} }
      post "genomes/nearest_actg",            to: "genomes#nearest_actg"

      post "clinvar/matches_for_chrom",       to: "clinvar#matches_for_chrom"
      post "clinvar/batch_exact_lookup",      to: "clinvar#batch_exact_lookup"
      post "clinvar/annotate_variants",       to: "clinvar#annotate_variants"
    end
  end
end
