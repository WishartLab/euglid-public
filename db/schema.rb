# This file is auto-generated from the current state of the database. Instead
# of editing this file, please use the migrations feature of Active Record to
# incrementally modify your database, and then regenerate this schema definition.
#
# This file is the source Rails uses to define your schema when running `bin/rails
# db:schema:load`. When creating a new database, `bin/rails db:schema:load` tends to
# be faster and is potentially less error prone than running all of your
# migrations from scratch. Old migrations may fail to apply correctly if those
# migrations use external dependencies or application code.
#
# It's strongly recommended that you check this file into your version control system.

ActiveRecord::Schema[8.0].define(version: 2026_12_16_230000) do
  # These are extensions that must be enabled in order to support this database
  enable_extension "pg_catalog.plpgsql"
  enable_extension "pg_trgm"
  enable_extension "pgcrypto"

  # Custom types defined in this database.
  # Note that some types may not work with other database engines. Be careful if changing database.
  create_enum "annotation_mode", ["reference", "abinitio"]
  create_enum "gene_interaction_confidence", ["high", "medium", "low", "inferred"]
  create_enum "gene_interaction_type", ["activates", "represses", "binds"]
  create_enum "job_status", ["pending", "queued", "running", "completed", "failed", "cancelled"]
  create_enum "job_type", ["reference", "file", "vcf_file", "annotated_table", "eukaryote_vcf"]

  create_table "allele_annotations", force: :cascade do |t|
    t.bigint "allele_id", null: false
    t.bigint "analysis_run_id"
    t.string "source_key", null: false
    t.string "match_method"
    t.jsonb "payload", default: {}, null: false
    t.datetime "created_at", null: false
    t.datetime "updated_at", null: false
    t.string "catalog_snapshot"
    t.index ["allele_id", "analysis_run_id", "source_key"], name: "idx_allele_annotations_unique", unique: true
    t.index ["allele_id", "source_key", "catalog_snapshot"], name: "idx_allele_annotations_cache", unique: true, where: "(analysis_run_id IS NULL)"
    t.index ["allele_id"], name: "index_allele_annotations_on_allele_id"
    t.index ["analysis_run_id"], name: "index_allele_annotations_on_analysis_run_id"
  end

  create_table "alleles", force: :cascade do |t|
    t.string "assembly_accession", null: false
    t.string "chromosome_accession", null: false
    t.string "chrom_label"
    t.bigint "pos", null: false
    t.bigint "end_pos", null: false
    t.text "ref", null: false
    t.text "alt", null: false
    t.string "allele_hash", null: false
    t.string "variant_class", null: false
    t.bigint "genome_id"
    t.bigint "chromosome_id"
    t.datetime "created_at", null: false
    t.index ["allele_hash"], name: "index_alleles_on_allele_hash", unique: true
    t.index ["assembly_accession", "chromosome_accession", "pos"], name: "idx_on_assembly_accession_chromosome_accession_pos_50d349f3c9"
    t.index ["chromosome_id"], name: "index_alleles_on_chromosome_id"
    t.index ["genome_id"], name: "index_alleles_on_genome_id"
  end

  create_table "analysis_passes", force: :cascade do |t|
    t.bigint "analysis_run_id", null: false
    t.bigint "filter_set_id", null: false
    t.integer "ordinal", null: false
    t.string "label"
    t.integer "variant_count"
    t.integer "new_variant_count"
    t.datetime "evaluated_at"
    t.datetime "created_at", null: false
    t.datetime "updated_at", null: false
    t.string "unavailable_fields", default: [], null: false, array: true
    t.string "template", default: "rare_disease", null: false
    t.index ["analysis_run_id", "template", "ordinal"], name: "index_analysis_passes_on_run_template_ordinal", unique: true
    t.index ["analysis_run_id"], name: "index_analysis_passes_on_analysis_run_id"
    t.index ["filter_set_id"], name: "index_analysis_passes_on_filter_set_id"
  end

  create_table "analysis_runs", force: :cascade do |t|
    t.bigint "job_id", null: false
    t.string "assembly_accession", null: false
    t.string "annotation_provider", null: false
    t.string "study_design", null: false
    t.boolean "joint_called"
    t.string "variant_caller"
    t.string "available_fields", default: [], null: false, array: true
    t.bigint "annotation_profile_id"
    t.string "pipeline_version"
    t.string "reference_fasta_md5"
    t.jsonb "tool_versions", default: {}, null: false
    t.string "normalization_status"
    t.integer "records_in"
    t.integer "records_loaded"
    t.integer "records_rejected"
    t.jsonb "stage_timings", default: {}, null: false
    t.datetime "created_at", null: false
    t.datetime "updated_at", null: false
    t.string "phenotype_terms", default: [], null: false, array: true
    t.index ["annotation_profile_id"], name: "index_analysis_runs_on_annotation_profile_id"
    t.index ["job_id"], name: "index_analysis_runs_on_job_id"
    t.index ["study_design"], name: "index_analysis_runs_on_study_design"
  end

  create_table "annotation_profiles", force: :cascade do |t|
    t.string "key", null: false
    t.integer "version", null: false
    t.string "column_signature", null: false
    t.jsonb "mapping", null: false
    t.text "notes"
    t.datetime "created_at", null: false
    t.datetime "updated_at", null: false
    t.index ["column_signature"], name: "index_annotation_profiles_on_column_signature"
    t.index ["key", "version"], name: "index_annotation_profiles_on_key_and_version", unique: true
  end

  create_table "blazer_audits", force: :cascade do |t|
    t.bigint "user_id"
    t.bigint "query_id"
    t.text "statement"
    t.string "data_source"
    t.datetime "created_at"
    t.index ["query_id"], name: "index_blazer_audits_on_query_id"
    t.index ["user_id"], name: "index_blazer_audits_on_user_id"
  end

  create_table "blazer_checks", force: :cascade do |t|
    t.bigint "creator_id"
    t.bigint "query_id"
    t.string "state"
    t.string "schedule"
    t.text "emails"
    t.text "slack_channels"
    t.string "check_type"
    t.text "message"
    t.datetime "last_run_at"
    t.datetime "created_at", null: false
    t.datetime "updated_at", null: false
    t.index ["creator_id"], name: "index_blazer_checks_on_creator_id"
    t.index ["query_id"], name: "index_blazer_checks_on_query_id"
  end

  create_table "blazer_dashboard_queries", force: :cascade do |t|
    t.bigint "dashboard_id"
    t.bigint "query_id"
    t.integer "position"
    t.datetime "created_at", null: false
    t.datetime "updated_at", null: false
    t.index ["dashboard_id"], name: "index_blazer_dashboard_queries_on_dashboard_id"
    t.index ["query_id"], name: "index_blazer_dashboard_queries_on_query_id"
  end

  create_table "blazer_dashboards", force: :cascade do |t|
    t.bigint "creator_id"
    t.string "name"
    t.datetime "created_at", null: false
    t.datetime "updated_at", null: false
    t.index ["creator_id"], name: "index_blazer_dashboards_on_creator_id"
  end

  create_table "blazer_queries", force: :cascade do |t|
    t.bigint "creator_id"
    t.string "name"
    t.text "description"
    t.text "statement"
    t.string "data_source"
    t.string "status"
    t.datetime "created_at", null: false
    t.datetime "updated_at", null: false
    t.index ["creator_id"], name: "index_blazer_queries_on_creator_id"
  end

  create_table "case_report_versions", force: :cascade do |t|
    t.bigint "case_report_id", null: false
    t.integer "number", null: false
    t.string "stage", null: false
    t.string "status", default: "draft", null: false
    t.text "conclusion"
    t.bigint "finding_allele_ids", default: [], null: false, array: true
    t.bigint "other_allele_ids", default: [], null: false, array: true
    t.text "amendment_reason"
    t.jsonb "content"
    t.string "content_sha256"
    t.string "drafted_by_user_id", null: false
    t.datetime "submitted_at"
    t.string "approved_by_user_id"
    t.datetime "approved_at"
    t.string "returned_by_user_id"
    t.datetime "returned_at"
    t.text "return_comment"
    t.string "pdf_path"
    t.string "pdf_sha256"
    t.text "pdf_error"
    t.datetime "created_at", null: false
    t.datetime "updated_at", null: false
    t.index ["case_report_id", "number"], name: "index_case_report_versions_on_case_report_id_and_number", unique: true
    t.index ["case_report_id"], name: "index_case_report_versions_on_case_report_id"
    t.check_constraint "stage::text = ANY (ARRAY['preliminary'::character varying, 'final'::character varying]::text[])", name: "case_report_versions_stage"
    t.check_constraint "status::text = ANY (ARRAY['draft'::character varying, 'submitted'::character varying, 'returned'::character varying, 'approved'::character varying]::text[])", name: "case_report_versions_status"
  end

  create_table "case_reports", force: :cascade do |t|
    t.bigint "analysis_run_id", null: false
    t.string "created_by_user_id", null: false
    t.datetime "created_at", null: false
    t.datetime "updated_at", null: false
    t.index ["analysis_run_id"], name: "index_case_reports_on_analysis_run_id", unique: true
  end

  create_table "chromosomes", force: :cascade do |t|
    t.string "chr_accession"
    t.string "genome_accession"
    t.bigint "sequence_length"
    t.bigint "adenine_count"
    t.bigint "cytosine_count"
    t.bigint "thymine_count"
    t.bigint "guanine_count"
    t.datetime "created_at", null: false
    t.datetime "updated_at", null: false
    t.bigint "genome_id"
    t.string "name", comment: "NCBI chr_name from the sequence report (I, II, MT, 2L, X). Display only; chr_accession is the key."
    t.string "ucsc_name", comment: "UCSC-style name from the sequence report (chrI, chrM)."
    t.string "genbank_accession", comment: "GenBank accession of the same sequence (BK006936.2)."
    t.string "role", comment: "Sequence-report role: assembled-molecule, unlocalized-scaffold, unplaced-scaffold, alt-scaffold, fix-patch, novel-patch."
    t.string "assembly_unit", comment: "Sequence-report assembly unit: Primary Assembly, non-nuclear, ALT_REF_LOCI_n, PATCHES."
    t.string "molecule_type", comment: "Sequence-report assigned_molecule_location_type: Chromosome, Mitochondrion, Chloroplast, Linkage Group, ...; nil = not recorded."
    t.index ["chr_accession"], name: "index_chromosomes_on_chr_accession", unique: true
    t.index ["genome_accession"], name: "index_chromosomes_on_genome_accession"
  end

  create_table "clinvar_protein_changes", force: :cascade do |t|
    t.string "gene_symbol", null: false
    t.string "transcript"
    t.integer "protein_position", null: false
    t.string "ref_aa", null: false
    t.string "alt_aa", null: false
    t.string "classification", null: false
    t.string "clinvar_significance"
    t.integer "review_stars"
    t.integer "variation_id", null: false
    t.datetime "created_at", null: false
    t.datetime "updated_at", null: false
    t.index ["gene_symbol", "protein_position"], name: "index_clinvar_protein_changes_on_residue"
    t.index ["variation_id", "protein_position", "ref_aa", "alt_aa"], name: "index_clinvar_protein_changes_unique", unique: true
  end

  create_table "clinvar_variants", force: :cascade do |t|
    t.string "chrom", null: false
    t.integer "pos", null: false
    t.string "ref", null: false
    t.string "alt", null: false
    t.integer "variation_id", null: false
    t.integer "allele_id"
    t.string "rs_id", default: ""
    t.string "clinical_significance", null: false
    t.text "conflicting_significance", default: ""
    t.string "review_status", default: ""
    t.text "disease_names", default: ""
    t.text "disease_db_ids", default: ""
    t.string "gene_info", default: ""
    t.string "molecular_consequence", default: ""
    t.string "variant_type", default: ""
    t.string "variant_type_so", default: ""
    t.string "origin", default: ""
    t.text "hgvs", default: ""
    t.text "other_identifiers", default: ""
    t.float "af_esp"
    t.float "af_exac"
    t.float "af_tgp"
    t.datetime "imported_at", default: -> { "CURRENT_TIMESTAMP" }, null: false
    t.datetime "created_at", null: false
    t.datetime "updated_at", null: false
    t.string "gene_symbol"
    t.integer "gene_id"
    t.string "hgnc_id"
    t.string "germline_classification"
    t.integer "clin_sig_simple"
    t.string "somatic_clinical_impact"
    t.string "oncogenicity_classification"
    t.date "last_evaluated"
    t.integer "number_submitters"
    t.string "rcv_accessions", default: [], array: true
    t.string "clingen_allele_id"
    t.string "omim_ids", default: [], array: true
    t.string "scv_ids", default: [], array: true
    t.jsonb "conditions", default: []
    t.date "source_release_date"
    t.index ["chrom", "pos", "ref", "alt"], name: "idx_clinvar_chrom_pos_ref_alt", unique: true, where: "((octet_length((ref)::text) <= 2000) AND (octet_length((alt)::text) <= 2000))"
    t.index ["chrom", "pos"], name: "idx_clinvar_chrom_pos"
    t.index ["clingen_allele_id"], name: "index_clinvar_variants_on_clingen_allele_id"
    t.index ["clinical_significance"], name: "index_clinvar_variants_on_clinical_significance"
    t.index ["conditions"], name: "index_clinvar_variants_on_conditions", using: :gin
    t.index ["gene_symbol"], name: "index_clinvar_variants_on_gene_symbol"
    t.index ["germline_classification"], name: "index_clinvar_variants_on_germline_classification"
    t.index ["rs_id"], name: "index_clinvar_variants_on_rs_id"
    t.index ["variation_id"], name: "index_clinvar_variants_on_variation_id", unique: true
  end

  create_table "eukaryote_variant_selections", force: :cascade do |t|
    t.bigint "job_id", null: false
    t.string "filter_digest", null: false
    t.jsonb "filters", default: {}, null: false
    t.string "status", default: "completed", null: false
    t.string "manifest_path"
    t.text "error_message"
    t.datetime "created_at", null: false
    t.datetime "updated_at", null: false
    t.string "export_status", default: "none", null: false
    t.string "export_path"
    t.text "export_error"
    t.index ["job_id", "filter_digest"], name: "index_eukaryote_selections_on_job_and_digest", unique: true
    t.index ["job_id"], name: "index_eukaryote_variant_selections_on_job_id"
    t.check_constraint "export_status::text = ANY (ARRAY['none'::character varying, 'queued'::character varying, 'running'::character varying, 'completed'::character varying, 'failed'::character varying]::text[])", name: "eukaryote_selection_export_status"
    t.check_constraint "status::text = ANY (ARRAY['queued'::character varying::text, 'running'::character varying::text, 'completed'::character varying::text, 'failed'::character varying::text])", name: "eukaryote_selection_status"
  end

  create_table "feedback_messages", force: :cascade do |t|
    t.string "topic", null: false
    t.text "body", null: false
    t.string "name"
    t.string "email"
    t.uuid "user_id"
    t.datetime "emailed_at"
    t.datetime "created_at", null: false
    t.datetime "updated_at", null: false
    t.index ["created_at"], name: "index_feedback_messages_on_created_at"
    t.index ["user_id"], name: "index_feedback_messages_on_user_id"
  end

  create_table "filter_sets", force: :cascade do |t|
    t.string "name", null: false
    t.integer "version", null: false
    t.string "definition_hash", null: false
    t.jsonb "definition", null: false
    t.text "description"
    t.string "author_user_id"
    t.boolean "locked", default: false, null: false
    t.datetime "created_at", null: false
    t.datetime "updated_at", null: false
    t.index ["definition_hash"], name: "index_filter_sets_on_definition_hash"
    t.index ["name", "version"], name: "index_filter_sets_on_name_and_version", unique: true
  end

  create_table "gene_interactions", force: :cascade do |t|
    t.bigint "source_gene_id", null: false
    t.bigint "target_gene_id", null: false
    t.bigint "genome_id", null: false
    t.enum "interaction_type", null: false, enum_type: "gene_interaction_type"
    t.enum "confidence", null: false, enum_type: "gene_interaction_confidence"
    t.string "source_db", null: false
    t.string "source_record_id", null: false
    t.text "evidence"
    t.text "pubmed_ids", default: [], array: true
    t.datetime "created_at", null: false
    t.datetime "updated_at", null: false
    t.index ["genome_id", "interaction_type", "confidence"], name: "idx_gene_interactions_genome_type_conf"
    t.index ["genome_id", "source_gene_id"], name: "idx_gene_interactions_genome_source"
    t.index ["genome_id", "target_gene_id"], name: "idx_gene_interactions_genome_target"
    t.index ["genome_id"], name: "index_gene_interactions_on_genome_id"
    t.index ["source_db", "source_record_id"], name: "idx_gene_interactions_source_lookup"
    t.index ["source_gene_id", "target_gene_id", "source_db"], name: "idx_gene_interactions_edge_unique", unique: true
    t.index ["source_gene_id"], name: "index_gene_interactions_on_source_gene_id"
    t.index ["target_gene_id"], name: "index_gene_interactions_on_target_gene_id"
    t.check_constraint "source_gene_id <> target_gene_id", name: "gene_interactions_no_self_loops"
  end

  create_table "gene_metabolites", force: :cascade do |t|
    t.string "rhea_id"
    t.datetime "created_at", null: false
    t.datetime "updated_at", null: false
    t.bigint "gene_id", null: false
    t.bigint "metabolite_id", null: false
    t.boolean "predicted"
    t.string "confidence"
    t.string "reference"
    t.index ["gene_id"], name: "index_gene_metabolites_on_gene_id"
    t.index ["rhea_id"], name: "index_gene_metabolites_on_rhea_id"
  end

  create_table "gene_panel_members", force: :cascade do |t|
    t.bigint "gene_panel_id", null: false
    t.string "gene_symbol", null: false
    t.string "ncbi_gene_id"
    t.jsonb "evidence", default: {}, null: false
    t.datetime "created_at", null: false
    t.datetime "updated_at", null: false
    t.index ["gene_panel_id", "gene_symbol"], name: "index_gene_panel_members_on_gene_panel_id_and_gene_symbol", unique: true
    t.index ["gene_panel_id"], name: "index_gene_panel_members_on_gene_panel_id"
    t.index ["gene_symbol"], name: "index_gene_panel_members_on_gene_symbol"
  end

  create_table "gene_panels", force: :cascade do |t|
    t.string "slug", null: false
    t.string "name", null: false
    t.text "description"
    t.string "source", default: "manual", null: false
    t.jsonb "definition", default: {}, null: false
    t.integer "gene_count", default: 0, null: false
    t.datetime "built_at"
    t.datetime "created_at", null: false
    t.datetime "updated_at", null: false
    t.index ["slug"], name: "index_gene_panels_on_slug", unique: true
  end

  create_table "gene_pathways", force: :cascade do |t|
    t.bigint "gene_id", null: false
    t.bigint "pathway_id", null: false
    t.datetime "created_at", null: false
    t.datetime "updated_at", null: false
    t.index ["gene_id", "pathway_id"], name: "index_gene_pathways_on_gene_id_and_pathway_id", unique: true
    t.index ["pathway_id"], name: "index_gene_pathways_on_pathway_id"
  end

  create_table "genes", force: :cascade do |t|
    t.string "name"
    t.text "gene_function"
    t.string "transcript_accession"
    t.string "protein_accession"
    t.string "chromosome_accession"
    t.string "genome_accession"
    t.bigint "gene_id"
    t.string "symbol"
    t.string "gene_type"
    t.string "locus_tag"
    t.bigint "start"
    t.bigint "stop"
    t.string "orientation"
    t.text "nucleotide_sequence"
    t.text "protein_sequence"
    t.float "molecular_weight"
    t.string "gc_content"
    t.string "gc_skew"
    t.float "theoretical_pi"
    t.float "uv_absorbance"
    t.string "cysteine_content"
    t.string "methionine_content"
    t.string "cys_met_ratio"
    t.string "tryptophan_content"
    t.string "tyrosine_content"
    t.string "tryp_tyr_ratio"
    t.jsonb "go_biological_processes", default: {}
    t.jsonb "go_cellular_components", default: {}
    t.jsonb "go_molecular_functions", default: {}
    t.boolean "gene_placed", default: false
    t.string "uniprot_accession"
    t.text "protein_name_full"
    t.text "gene_synonyms", default: [], array: true
    t.text "keywords", default: [], array: true
    t.jsonb "pathway", default: {}
    t.jsonb "catalytic_activity", default: {}
    t.text "subunit_structure"
    t.text "tissue_specificity"
    t.jsonb "disease_association", default: {}
    t.jsonb "subcellular_location", default: {}
    t.jsonb "protein_families", default: {}
    t.jsonb "domains", default: {}
    t.jsonb "active_sites", default: {}
    t.jsonb "binding_sites", default: {}
    t.jsonb "transmembrane_regions", default: {}
    t.jsonb "signal_peptide", default: {}
    t.text "pdb_ids", default: [], array: true
    t.text "interpro_ids", default: [], array: true
    t.text "pfam_ids", default: [], array: true
    t.text "ec_numbers", default: [], array: true
    t.string "protein_existence"
    t.datetime "created_at", null: false
    t.datetime "updated_at", null: false
    t.bigint "genome_id", null: false
    t.bigint "chromosome_id"
    t.string "biotype", comment: "NCBI gene_biotype from the GFF3 gene row (protein_coding, lncRNA, tRNA, pseudogene, V_segment, ...)."
    t.string "biotype_family", comment: "Drawing/filtering family: PROTEIN_CODING, LNCRNA, SMALL_RNA, PSEUDOGENE, IG_TCR, OTHER_RNA."
    t.jsonb "xrefs", comment: "Full Dbxref map from the GFF3 gene row: {GeneID, HGNC, MIM, Ensembl, SGD, FLYBASE, ...}. nil = not parsed yet."
    t.string "gene_gff_id", comment: "The GFF3 ID of the gene row (gene-YAL068C); unique within one annotation release, not across them."
    t.boolean "uniprot_reviewed", comment: "Swiss-Prot (true) or TrEMBL (false) entry behind uniprot_accession; nil when none joined."
    t.string "uniprot_match", comment: "Join step that found the UniProt entry: refseq, sequence, gene_protein, ncbi_link, gene_id."
    t.string "uniprot_isoform", comment: "UniProt isoform the stored protein is (P38398-1); nil when unknown."
    t.index ["chromosome_accession"], name: "index_genes_on_chromosome_accession"
    t.index ["gene_id"], name: "index_genes_on_gene_id"
    t.index ["gene_synonyms"], name: "index_genes_on_gene_synonyms", using: :gin
    t.index ["genome_accession"], name: "index_genes_on_genome_accession"
    t.index ["genome_id", "biotype_family"], name: "index_genes_on_genome_id_and_biotype_family"
    t.index ["genome_id", "chromosome_accession", "gene_id"], name: "index_genes_on_genome_contig_gene_id", unique: true
    t.index ["genome_id", "gene_id"], name: "index_genes_on_genome_id_and_gene_id"
    t.index ["go_biological_processes"], name: "index_genes_on_go_biological_processes", using: :gin
    t.index ["go_cellular_components"], name: "index_genes_on_go_cellular_components", using: :gin
    t.index ["go_molecular_functions"], name: "index_genes_on_go_molecular_functions", using: :gin
    t.index ["keywords"], name: "index_genes_on_keywords", using: :gin
    t.index ["locus_tag"], name: "index_genes_on_locus_tag"
    t.index ["protein_accession"], name: "index_genes_on_protein_accession"
    t.index ["symbol"], name: "index_genes_on_symbol"
    t.index ["transcript_accession"], name: "index_genes_on_transcript_accession"
    t.index ["uniprot_accession"], name: "index_genes_on_uniprot_accession"
  end

  create_table "genomes", force: :cascade do |t|
    t.string "accession_number", null: false
    t.string "paired_accession"
    t.string "status"
    t.text "message"
    t.text "error_msg"
    t.jsonb "cgview_json"
    t.string "cgview_json_path"
    t.string "similarity_tsv_path"
    t.string "sourmash_signature_path"
    t.integer "organism_id"
    t.string "genome_name"
    t.string "common_name"
    t.string "sequence_length"
    t.bigint "adenine_count"
    t.bigint "cytosine_count"
    t.bigint "thymine_count"
    t.bigint "guanine_count"
    t.bigint "nucleotide_count"
    t.bigint "genes"
    t.integer "chromosome_count"
    t.bigint "protein_count"
    t.bigint "protein_coding"
    t.bigint "non_coding"
    t.bigint "pseudogene"
    t.bigint "other_genes"
    t.string "busco_score"
    t.string "kingdom"
    t.string "phylum"
    t.string "class_name"
    t.string "order_name"
    t.string "family"
    t.string "genus"
    t.string "species"
    t.string "proteome_id"
    t.string "taxon_mnemonic"
    t.text "taxonomic_lineage"
    t.datetime "created_at", null: false
    t.datetime "updated_at", null: false
    t.string "reference_fasta_path", comment: "Absolute path to the bgzip'd whole-genome reference FASTA (all contigs)."
    t.string "reference_fai_path", comment: "Absolute path to the samtools .fai index (the .gzi sits beside it)."
    t.string "reference_fasta_md5", comment: "MD5 of the bgzip'd FASTA file, for integrity/version-lock checks."
    t.jsonb "assembly_stats", comment: "NCBI assembly_stats: N50/L50, contig and scaffold counts, total and ungapped length, gc_percent. nil = never fetched."
    t.jsonb "assembly_info", comment: "NCBI assembly_info subset: assembly_name, assembly_level, assembly_type, release_date, submitter, refseq_category, synonym, organelles. nil = never fetched."
    t.jsonb "annotation_info", comment: "NCBI annotation_info subset: name, provider, release_date, pipeline, method, busco. nil = never fetched."
    t.string "annotation_release", comment: "annotation_info.name (SGD R64-5-1, GCF_000001405.40-RS_2023_10): the annotation release the gene-structure and variant-bundle passes are pinned to."
    t.datetime "annotation_refreshed_at", comment: "When genes were last rebuilt from this assembly's own annotation (genomes:refresh_annotation)."
    t.jsonb "annotation_sources", comment: "Counts and source versions from that rebuild: UniProt release and matches, InterPro coverage, GO by source."
    t.string "superseded_by", comment: "Accession of the assembly that replaces this one; a complete genome is retired once that one is complete."
    t.datetime "suppressed_at", comment: "When the genome was retired (status suppressed) and its folder moved out of the genomes tree."
    t.text "other_names", comment: "NCBI taxonomy synonyms and other common names, one per line (genomes:refresh_other_names)."
    t.virtual "search_text", type: :text, as: "lower((((((((((((((((COALESCE(common_name, ''::character varying))::text || '\n'::text) || (COALESCE(species, ''::character varying))::text) || '\n'::text) || (COALESCE(genome_name, ''::character varying))::text) || '\n'::text) || COALESCE(other_names, ''::text)) || '\n'::text) || (COALESCE(genus, ''::character varying))::text) || '\n'::text) || (COALESCE(family, ''::character varying))::text) || '\n'::text) || (COALESCE(accession_number, ''::character varying))::text) || '\n'::text) || (COALESCE(paired_accession, ''::character varying))::text))", stored: true
    t.string "proteome_signature_path", comment: "sourmash sketch of the reference's NCBI proteins (protein k=10), for matching distant uploads."
    t.index ["accession_number"], name: "index_genomes_on_accession_number", unique: true
    t.index ["annotation_release"], name: "index_genomes_on_annotation_release"
    t.index ["class_name"], name: "index_genomes_on_class_name"
    t.index ["family"], name: "index_genomes_on_family"
    t.index ["genus"], name: "index_genomes_on_genus"
    t.index ["kingdom"], name: "index_genomes_on_kingdom"
    t.index ["order_name"], name: "index_genomes_on_order_name"
    t.index ["phylum"], name: "index_genomes_on_phylum"
    t.index ["reference_fasta_path"], name: "index_genomes_on_reference_fasta_path", where: "(reference_fasta_path IS NOT NULL)"
    t.index ["search_text"], name: "index_genomes_on_search_text", opclass: :gin_trgm_ops, using: :gin
    t.index ["species"], name: "index_genomes_on_species"
    t.index ["superseded_by"], name: "index_genomes_on_superseded_by"
  end

  create_table "helixer_predictions", force: :cascade do |t|
    t.bigint "job_id", null: false
    t.string "state", default: "running", null: false
    t.string "lineage", comment: "Helixer lineage model chosen from the reference's NCBI lineage."
    t.text "lineage_basis"
    t.text "reason", comment: "Why it is not needed, declined, unavailable, failed or cancelled, in words for the submitter."
    t.text "error_detail", comment: "Raw diagnostic of a failure. Admin-only."
    t.integer "attempt", default: 1, null: false
    t.string "step"
    t.integer "queue_ahead", comment: "Predictions ahead of this one on the GPU host while it waits there."
    t.jsonb "summary", default: {}, null: false
    t.jsonb "run", default: {}, null: false, comment: "helixer.run.json: build, model, GPU, parameters, run time."
    t.datetime "running_since", comment: "When the GPU host first reported it running."
    t.datetime "finished_at"
    t.datetime "comparison_released_at", comment: "When the comparison stopped reading the upload."
    t.datetime "unreachable_since", comment: "Since when the GPU or pipeline host has not answered."
    t.datetime "created_at", null: false
    t.datetime "updated_at", null: false
    t.index ["job_id"], name: "index_helixer_predictions_on_job_id", unique: true
    t.index ["state"], name: "index_helixer_predictions_running", where: "((state)::text = 'running'::text)"
    t.check_constraint "state::text = ANY (ARRAY['running'::character varying, 'completed'::character varying, 'not_needed'::character varying, 'declined'::character varying, 'unavailable'::character varying, 'failed'::character varying, 'cancelled'::character varying]::text[])", name: "helixer_predictions_state_check"
  end

  create_table "job_shares", force: :cascade do |t|
    t.bigint "job_id", null: false
    t.string "token_digest", null: false
    t.datetime "expires_at", null: false
    t.datetime "revoked_at"
    t.datetime "created_at", null: false
    t.datetime "updated_at", null: false
    t.index ["job_id", "revoked_at"], name: "index_job_shares_on_job_id_and_revoked_at"
    t.index ["job_id"], name: "index_job_shares_on_job_id"
    t.index ["token_digest"], name: "index_job_shares_on_token_digest", unique: true
  end

  create_table "jobs", force: :cascade do |t|
    t.string "job_id", limit: 255, null: false
    t.enum "job_type", null: false, enum_type: "job_type"
    t.enum "status", default: "pending", null: false, enum_type: "job_status"
    t.string "current_step"
    t.integer "progress", default: 0
    t.string "reference_species_id"
    t.string "reference_accession"
    t.enum "annotation_mode", enum_type: "annotation_mode"
    t.string "genome_filename"
    t.string "genome_file_path"
    t.string "rnaseq_filename"
    t.string "rnaseq_file_path"
    t.string "result_accession"
    t.text "error_message"
    t.string "user_id"
    t.string "submitter_key"
    t.datetime "started_at"
    t.datetime "completed_at"
    t.datetime "created_at", null: false
    t.datetime "updated_at", null: false
    t.float "similarity_score"
    t.string "comparison_status", default: "none", null: false
    t.text "comparison_error"
    t.string "precheck_state", default: "none", null: false
    t.datetime "awaiting_confirmation_at"
    t.jsonb "scan_stats"
    t.jsonb "match_candidates"
    t.datetime "upload_purged_at"
    t.jsonb "reference_details", default: {}, null: false
    t.jsonb "pedigree_roles", default: {}, null: false
    t.boolean "joint_called"
    t.jsonb "source_files", default: [], null: false
    t.string "claim_digest"
    t.string "filter_template"
    t.string "phenotype_terms", default: [], null: false, array: true
    t.bigint "variant_reference_bundle_id"
    t.jsonb "eukaryote_options", default: {}, null: false
    t.string "variant_manifest_path"
    t.text "error_detail", comment: "Raw diagnostic of the last unanticipated failure (class: message). Admin-only; never sent to the job's owner."
    t.integer "comparison_queue_ahead", comment: "Comparisons ahead of this one on the pipeline host while it waits there; null once it starts."
    t.jsonb "pedigree", default: {}, null: false
    t.jsonb "structural_files", default: [], null: false
    t.string "source_build"
    t.jsonb "mitochondrial_file"
    t.string "input_sample", comment: "The sample input (config/sample_inputs.yml kind) whose file this upload is, byte for byte; null for any other file."
    t.boolean "sample_stored", default: false, null: false, comment: "The stored run of its input_sample: readable by anyone, kept past retention, and opened by unchanged sample submissions."
    t.bigint "replay_of_id", comment: "The stored run this sample submission opened instead of running again."
    t.string "genome_accession", comment: "The NCBI assembly accession a FASTA submission named instead of uploading a file; null for an upload."
    t.boolean "helixer_opt_out", default: false, null: false, comment: "The submitter asked that this genome not be sent to Hugging Face, so Helixer is not run on it."
    t.index ["claim_digest", "created_at"], name: "index_jobs_on_claim_digest_and_created_at"
    t.index ["input_sample"], name: "index_jobs_one_stored_run_per_sample", unique: true, where: "sample_stored"
    t.index ["job_id"], name: "index_jobs_on_job_id", unique: true
    t.index ["precheck_state"], name: "index_jobs_awaiting_confirmation", where: "((precheck_state)::text = 'awaiting_confirmation'::text)"
    t.index ["replay_of_id"], name: "index_jobs_on_replay_of_id"
    t.index ["status"], name: "index_jobs_on_status"
    t.index ["submitter_key", "created_at"], name: "index_jobs_on_submitter_key_and_created_at"
    t.index ["user_id"], name: "index_jobs_on_user_id"
    t.index ["variant_reference_bundle_id"], name: "index_jobs_on_variant_reference_bundle_id"
  end

  create_table "metabolites", force: :cascade do |t|
    t.string "euklid_id", null: false
    t.string "chebi_id"
    t.string "hmdb_id"
    t.text "name"
    t.boolean "export", default: true, null: false
    t.text "description"
    t.string "cas"
    t.string "state"
    t.text "smiles"
    t.string "formula"
    t.text "inchi"
    t.string "inchikey"
    t.text "iupac"
    t.string "logp"
    t.string "pka"
    t.decimal "average_mass", precision: 9, scale: 2
    t.decimal "mono_mass", precision: 9, scale: 2
    t.string "alogps_solubility"
    t.string "alogps_logp"
    t.string "acceptor_count"
    t.string "donor_count"
    t.string "rotatable_bond_count"
    t.string "polar_surface_area"
    t.string "refractivity"
    t.string "polarizability"
    t.string "traditional_iupac"
    t.integer "formal_charge"
    t.string "physiological_charge"
    t.string "pka_strongest_acidic"
    t.string "pka_strongest_basic"
    t.datetime "created_at", null: false
    t.datetime "updated_at", null: false
    t.index ["chebi_id"], name: "index_metabolites_on_chebi_id"
    t.index ["euklid_id"], name: "index_metabolites_on_euklid_id", unique: true
    t.index ["hmdb_id"], name: "index_metabolites_on_hmdb_id"
    t.index ["inchikey"], name: "index_metabolites_on_inchikey"
  end

  create_table "metabolomes", force: :cascade do |t|
    t.datetime "created_at", null: false
    t.datetime "updated_at", null: false
    t.bigint "genome_id", null: false
    t.bigint "metabolite_id", null: false
    t.boolean "predicted"
    t.string "confidence"
    t.string "reference"
    t.index ["genome_id", "metabolite_id"], name: "index_metabolomes_on_genome_id_and_metabolite_id"
  end

  create_table "pathways", force: :cascade do |t|
    t.string "pathwhiz_id"
    t.string "smpdb_id"
    t.string "name"
    t.datetime "created_at", null: false
    t.datetime "updated_at", null: false
  end

  create_table "protein_features", force: :cascade do |t|
    t.string "gene_symbol", null: false
    t.string "uniprot_accession", null: false
    t.string "feature_type", null: false
    t.string "name"
    t.integer "start_pos", null: false
    t.integer "end_pos", null: false
    t.integer "protein_length"
    t.datetime "created_at", null: false
    t.datetime "updated_at", null: false
    t.index ["gene_symbol", "start_pos", "end_pos"], name: "index_protein_features_on_gene_and_span"
    t.index ["uniprot_accession", "feature_type", "start_pos", "end_pos"], name: "index_protein_features_unique_span", unique: true
  end

  create_table "reference_data_releases", force: :cascade do |t|
    t.string "source", null: false
    t.string "version"
    t.string "sha256", null: false
    t.bigint "record_count", null: false
    t.datetime "imported_at", null: false
    t.datetime "created_at", null: false
    t.datetime "updated_at", null: false
    t.index ["source"], name: "index_reference_data_releases_on_source", unique: true
  end

  create_table "reference_evidence_records", force: :cascade do |t|
    t.string "source", null: false
    t.string "record_key", null: false
    t.string "gene_symbol"
    t.string "gene_id"
    t.string "disease_id"
    t.string "phenotype_id"
    t.string "classification"
    t.string "inheritance"
    t.bigint "variation_id"
    t.jsonb "payload", default: {}, null: false
    t.datetime "created_at", null: false
    t.datetime "updated_at", null: false
    t.index ["disease_id"], name: "index_reference_evidence_records_on_disease_id", where: "(disease_id IS NOT NULL)"
    t.index ["gene_symbol", "source"], name: "index_reference_evidence_records_on_gene_symbol_and_source", where: "(gene_symbol IS NOT NULL)"
    t.index ["phenotype_id"], name: "index_reference_evidence_records_on_phenotype_id", where: "(phenotype_id IS NOT NULL)"
    t.index ["source", "record_key"], name: "idx_reference_evidence_source_key", unique: true
    t.index ["variation_id", "source"], name: "index_reference_evidence_records_on_variation_id_and_source", where: "(variation_id IS NOT NULL)"
  end

  create_table "reference_terms", force: :cascade do |t|
    t.string "ontology", null: false
    t.string "term_id", null: false
    t.text "name"
    t.text "definition"
    t.string "synonyms", default: [], null: false, array: true
    t.string "xrefs", default: [], null: false, array: true
    t.jsonb "payload", default: {}, null: false
    t.datetime "created_at", null: false
    t.datetime "updated_at", null: false
    t.index ["ontology", "term_id"], name: "index_reference_terms_on_ontology_and_term_id", unique: true
    t.index ["xrefs"], name: "index_reference_terms_on_xrefs", using: :gin
  end

  create_table "regulatory_binding_sites", force: :cascade do |t|
    t.bigint "genome_id", null: false
    t.bigint "ncbi_gene_id", null: false
    t.string "chromosome_accession", null: false
    t.integer "start", null: false
    t.integer "stop", null: false
    t.string "strand"
    t.string "source_db", null: false
    t.string "method"
    t.string "external_id"
    t.datetime "created_at", null: false
    t.datetime "updated_at", null: false
    t.index ["genome_id", "chromosome_accession", "start"], name: "idx_binding_sites_genome_locus"
    t.index ["genome_id", "ncbi_gene_id"], name: "idx_binding_sites_genome_factor"
  end

  create_table "regulatory_factor_families", force: :cascade do |t|
    t.bigint "genome_id", null: false
    t.bigint "ncbi_gene_id", null: false
    t.string "name", null: false
    t.string "family", null: false
    t.string "dbds"
    t.string "motif_status", null: false
    t.string "source_id", null: false
    t.string "source_db", null: false
    t.datetime "created_at", null: false
    t.datetime "updated_at", null: false
    t.index ["genome_id", "ncbi_gene_id"], name: "idx_regulatory_factor_families_gene", unique: true
  end

  create_table "regulatory_go_terms", force: :cascade do |t|
    t.bigint "genome_id", null: false
    t.bigint "ncbi_gene_id", null: false
    t.string "go_id", null: false
    t.string "name", null: false
    t.integer "targets_with_term", null: false
    t.integer "targets_tested", null: false
    t.integer "genes_with_term", null: false
    t.integer "genes_tested", null: false
    t.float "fold", null: false
    t.float "p_adjusted", null: false
    t.datetime "created_at", null: false
    t.datetime "updated_at", null: false
    t.index ["genome_id", "ncbi_gene_id", "p_adjusted"], name: "idx_regulatory_go_terms_factor"
  end

  create_table "regulatory_motifs", force: :cascade do |t|
    t.bigint "genome_id", null: false
    t.bigint "ncbi_gene_id", null: false
    t.string "matrix_id", null: false
    t.string "name", null: false
    t.string "tf_class"
    t.string "tf_family"
    t.integer "matrix_taxon_ids", default: [], null: false, array: true
    t.string "matched_by", null: false
    t.jsonb "pfm", null: false
    t.datetime "created_at", null: false
    t.datetime "updated_at", null: false
    t.index ["genome_id", "ncbi_gene_id", "matrix_id"], name: "idx_regulatory_motifs_gene_matrix", unique: true
  end

  create_table "run_variants", force: :cascade do |t|
    t.bigint "analysis_run_id", null: false
    t.bigint "allele_id", null: false
    t.string "filter_status"
    t.integer "site_depth"
    t.float "qual"
    t.float "vqslod"
    t.float "fs"
    t.float "qd"
    t.float "mq"
    t.float "mq_rank_sum"
    t.float "read_pos_rank_sum"
    t.float "gq_mean"
    t.string "culprit"
    t.boolean "multi_allelic", default: false
    t.text "original_key"
    t.string "inheritance"
    t.float "pp_dnm"
    t.string "dng_confidence"
    t.integer "first_pass_ordinal"
    t.jsonb "extra", default: {}, null: false
    t.string "comp_het_group"
    t.string "comp_het_status"
    t.string "first_pass_template"
    t.index ["allele_id"], name: "index_run_variants_on_allele_id"
    t.index ["analysis_run_id", "allele_id"], name: "index_run_variants_on_analysis_run_id_and_allele_id", unique: true
    t.index ["analysis_run_id", "comp_het_group"], name: "index_run_variants_on_comp_het_group", where: "(comp_het_group IS NOT NULL)"
    t.index ["analysis_run_id", "first_pass_ordinal"], name: "index_run_variants_on_analysis_run_id_and_first_pass_ordinal"
    t.index ["analysis_run_id", "inheritance"], name: "index_run_variants_on_analysis_run_id_and_inheritance"
  end

  create_table "samples", force: :cascade do |t|
    t.bigint "analysis_run_id", null: false
    t.string "name", null: false
    t.integer "ordinal", null: false
    t.string "family_id"
    t.string "pedigree_role"
    t.boolean "affected"
    t.string "sex"
    t.datetime "created_at", null: false
    t.datetime "updated_at", null: false
    t.index ["analysis_run_id", "family_id"], name: "index_samples_on_analysis_run_id_and_family_id"
    t.index ["analysis_run_id", "ordinal"], name: "index_samples_on_analysis_run_id_and_ordinal", unique: true
    t.index ["analysis_run_id"], name: "index_samples_on_analysis_run_id"
  end

  create_table "species_profiles", force: :cascade do |t|
    t.string "species", null: false
    t.string "status", null: false
    t.string "matched_name"
    t.string "article_title"
    t.string "article_url"
    t.bigint "article_revision"
    t.text "extract"
    t.string "image_page_url"
    t.string "image_author"
    t.string "image_licence"
    t.string "image_licence_url"
    t.string "image_content_type"
    t.integer "image_width"
    t.integer "image_height"
    t.string "image_sha256"
    t.binary "image_data"
    t.text "error"
    t.datetime "fetched_at", null: false
    t.datetime "created_at", null: false
    t.datetime "updated_at", null: false
    t.index ["species"], name: "index_species_profiles_on_species", unique: true
    t.check_constraint "status::text = ANY (ARRAY['found'::character varying, 'not_found'::character varying, 'failed'::character varying]::text[])", name: "species_profiles_status_check"
  end

  create_table "transcripts", force: :cascade do |t|
    t.bigint "genome_id", null: false
    t.bigint "gene_id"
    t.bigint "chromosome_id"
    t.string "genome_accession"
    t.string "chromosome_accession", null: false
    t.string "transcript_accession"
    t.string "protein_accession"
    t.string "ncbi_gene_id"
    t.string "gene_symbol"
    t.string "locus_tag"
    t.string "transcript_gff_id"
    t.string "gene_gff_id"
    t.string "feature_type"
    t.string "gene_biotype"
    t.text "product"
    t.integer "start", null: false
    t.integer "stop", null: false
    t.string "orientation"
    t.jsonb "exons", default: [], null: false
    t.jsonb "cds", default: [], null: false
    t.jsonb "utr5", default: [], null: false
    t.jsonb "utr3", default: [], null: false
    t.jsonb "cds_phases", default: [], null: false
    t.integer "exon_count", default: 0, null: false
    t.integer "coding_start"
    t.integer "coding_stop"
    t.boolean "pseudo", default: false, null: false
    t.boolean "partial", default: false, null: false
    t.boolean "is_representative", default: false, null: false
    t.text "tags", default: [], array: true
    t.datetime "created_at", null: false
    t.datetime "updated_at", null: false
    t.integer "transl_table", comment: "NCBI genetic code id from the GFF3 CDS rows; nil = not recorded (assume 1)"
    t.index ["chromosome_accession", "start", "stop"], name: "index_transcripts_on_contig_range"
    t.index ["chromosome_accession", "start", "stop"], name: "index_transcripts_on_contig_range_representative", where: "is_representative"
    t.index ["chromosome_id"], name: "index_transcripts_on_chromosome_id"
    t.index ["gene_id"], name: "index_transcripts_on_gene_id"
    t.index ["gene_symbol"], name: "index_transcripts_on_gene_symbol"
    t.index ["genome_id", "transcript_gff_id"], name: "index_transcripts_on_genome_gff_id_unique", unique: true
    t.index ["genome_id"], name: "index_transcripts_on_genome_id"
    t.index ["ncbi_gene_id"], name: "index_transcripts_on_ncbi_gene_id"
    t.index ["protein_accession"], name: "index_transcripts_on_protein_accession"
    t.index ["transcript_accession"], name: "index_transcripts_on_transcript_accession"
  end

  create_table "users", id: :uuid, default: -> { "gen_random_uuid()" }, force: :cascade do |t|
    t.string "email", default: "", null: false
    t.string "encrypted_password", default: "", null: false
    t.string "reset_password_token"
    t.datetime "reset_password_sent_at"
    t.datetime "remember_created_at"
    t.datetime "created_at", null: false
    t.datetime "updated_at", null: false
    t.boolean "admin", default: false, null: false
    t.boolean "reviewer", default: false, null: false
    t.index ["email"], name: "index_users_on_email", unique: true
    t.index ["reset_password_token"], name: "index_users_on_reset_password_token", unique: true
  end

  create_table "variant_assessments", force: :cascade do |t|
    t.bigint "allele_id", null: false
    t.bigint "analysis_run_id"
    t.string "classification", null: false
    t.string "criteria", default: [], null: false, array: true
    t.string "condition"
    t.string "inheritance_asserted"
    t.text "rationale"
    t.string "author_user_id", null: false
    t.bigint "supersedes_id"
    t.datetime "asserted_at", null: false
    t.datetime "created_at", null: false
    t.datetime "updated_at", null: false
    t.index ["allele_id", "asserted_at"], name: "index_variant_assessments_on_allele_id_and_asserted_at"
    t.index ["allele_id"], name: "index_variant_assessments_on_allele_id"
    t.index ["analysis_run_id"], name: "index_variant_assessments_on_analysis_run_id"
    t.index ["supersedes_id"], name: "index_variant_assessments_on_supersedes_id", unique: true, where: "(supersedes_id IS NOT NULL)"
  end

  create_table "variant_calls", force: :cascade do |t|
    t.bigint "analysis_run_id", null: false
    t.bigint "sample_id", null: false
    t.bigint "allele_id", null: false
    t.string "genotype"
    t.string "zygosity"
    t.boolean "phased", default: false, null: false
    t.integer "depth"
    t.integer "genotype_quality"
    t.integer "allele_depth_ref"
    t.integer "allele_depth_alt"
    t.float "vaf"
    t.string "phred_likelihoods"
    t.string "phase_set"
    t.jsonb "format_fields", default: {}, null: false
    t.index ["allele_id"], name: "index_variant_calls_on_allele_id"
    t.index ["analysis_run_id", "allele_id"], name: "index_variant_calls_on_analysis_run_id_and_allele_id"
    t.index ["sample_id", "allele_id"], name: "index_variant_calls_on_sample_id_and_allele_id", unique: true
  end

  create_table "variant_reference_bundles", force: :cascade do |t|
    t.bigint "genome_id", null: false
    t.string "assembly_accession", null: false
    t.string "annotation_release", null: false
    t.string "status", default: "preparing", null: false
    t.string "manifest_path"
    t.string "digest"
    t.jsonb "preparation", default: {}, null: false
    t.jsonb "metadata", default: {}, null: false
    t.text "error_message"
    t.datetime "created_at", null: false
    t.datetime "updated_at", null: false
    t.index ["digest"], name: "index_variant_reference_bundles_on_digest", unique: true
    t.index ["genome_id"], name: "index_variant_reference_bundles_on_genome_id"
    t.check_constraint "status::text = ANY (ARRAY['preparing'::character varying::text, 'building'::character varying::text, 'ready'::character varying::text, 'failed'::character varying::text, 'retired'::character varying::text])", name: "variant_bundle_status"
  end

  create_table "variant_reference_requests", force: :cascade do |t|
    t.bigint "genome_id", null: false
    t.string "status", default: "requested", null: false
    t.integer "request_count", default: 1, null: false
    t.datetime "first_requested_at", null: false
    t.datetime "last_requested_at", null: false
    t.text "decision_note"
    t.datetime "created_at", null: false
    t.datetime "updated_at", null: false
    t.index ["genome_id"], name: "index_variant_reference_requests_on_genome_id", unique: true
    t.check_constraint "status::text = ANY (ARRAY['requested'::character varying::text, 'building'::character varying::text, 'fulfilled'::character varying::text, 'declined'::character varying::text])", name: "variant_reference_requests_status_check"
  end

  add_foreign_key "allele_annotations", "alleles"
  add_foreign_key "allele_annotations", "analysis_runs", on_delete: :cascade
  add_foreign_key "alleles", "chromosomes"
  add_foreign_key "alleles", "genomes"
  add_foreign_key "analysis_passes", "analysis_runs", on_delete: :cascade
  add_foreign_key "analysis_passes", "filter_sets"
  add_foreign_key "analysis_runs", "annotation_profiles"
  add_foreign_key "analysis_runs", "jobs", on_delete: :cascade
  add_foreign_key "case_report_versions", "case_reports", on_delete: :cascade
  add_foreign_key "case_reports", "analysis_runs", on_delete: :cascade
  add_foreign_key "chromosomes", "genomes", on_delete: :nullify
  add_foreign_key "eukaryote_variant_selections", "jobs", on_delete: :cascade
  add_foreign_key "feedback_messages", "users", on_delete: :nullify
  add_foreign_key "gene_interactions", "genes", column: "source_gene_id", on_delete: :cascade
  add_foreign_key "gene_interactions", "genes", column: "target_gene_id", on_delete: :cascade
  add_foreign_key "gene_interactions", "genomes", on_delete: :cascade
  add_foreign_key "gene_metabolites", "genes", on_delete: :cascade
  add_foreign_key "gene_metabolites", "metabolites", on_delete: :cascade
  add_foreign_key "gene_panel_members", "gene_panels"
  add_foreign_key "gene_pathways", "genes"
  add_foreign_key "gene_pathways", "pathways"
  add_foreign_key "genes", "chromosomes", on_delete: :nullify
  add_foreign_key "genes", "genomes", on_delete: :cascade
  add_foreign_key "helixer_predictions", "jobs", on_delete: :cascade
  add_foreign_key "job_shares", "jobs", on_delete: :cascade
  add_foreign_key "jobs", "jobs", column: "replay_of_id", on_delete: :cascade
  add_foreign_key "jobs", "variant_reference_bundles"
  add_foreign_key "metabolomes", "genomes", on_delete: :cascade
  add_foreign_key "metabolomes", "metabolites", on_delete: :cascade
  add_foreign_key "regulatory_binding_sites", "genomes", on_delete: :cascade
  add_foreign_key "regulatory_factor_families", "genomes", on_delete: :cascade
  add_foreign_key "regulatory_go_terms", "genomes", on_delete: :cascade
  add_foreign_key "regulatory_motifs", "genomes", on_delete: :cascade
  add_foreign_key "run_variants", "alleles"
  add_foreign_key "run_variants", "analysis_runs", on_delete: :cascade
  add_foreign_key "samples", "analysis_runs", on_delete: :cascade
  add_foreign_key "variant_assessments", "alleles"
  add_foreign_key "variant_assessments", "analysis_runs", on_delete: :nullify
  add_foreign_key "variant_assessments", "variant_assessments", column: "supersedes_id"
  add_foreign_key "variant_calls", "alleles"
  add_foreign_key "variant_calls", "analysis_runs", on_delete: :cascade
  add_foreign_key "variant_calls", "samples", on_delete: :cascade
  add_foreign_key "variant_reference_bundles", "genomes"
  add_foreign_key "variant_reference_requests", "genomes"
end
