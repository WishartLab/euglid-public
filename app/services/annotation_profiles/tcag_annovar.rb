# The TCAG ANNOVAR annotated-table format: the ~160-column TSV a lab receives back
# from The Centre for Applied Genomics after submitting a VCF. This module IS the
# column specification — it maps every column to a canonical field and role so the
# ingest is producer-agnostic. Any column NOT listed here is preserved verbatim in
# run_variants.extra; nothing is dropped.
#
# Roles (see AnnotationProfile::ROLES):
#   locus       -> alleles (chrom/pos/ref/alt/type)
#   site_qc     -> run_variants typed column
#   derived     -> run_variants derived column (pp_dnm, dng_confidence)
#   annotation  -> allele_annotations.payload (jsonb; the long tail)
#   genotype    -> variant_calls (per-sample; see SAMPLE_FIELDS)
#
# The canonical field names here are the vocabulary the filter engine (Stage B) and
# the detail panel (Stage C) speak. Keep them stable.
module AnnotationProfiles
  module TcagAnnovar
    KEY     = "tcag_annovar".freeze
    VERSION = 1

    # Per-sample columns look like "<sample>:<field>", e.g. "NEWGS01_C_00_0001:GQ".
    # The suffix set is closed (below), which is what distinguishes a genotype column
    # from a single-column namespace such as "DNG_exact:PP_DNM".
    SAMPLE_SUFFIXES = %w[
      Zygosity Genotype DP AD_REF AD_ALT GQ PL GT_PostNorm GT_PreNorm PhaseGT PhaseID
    ].freeze
    SAMPLE_PATTERN = "^(?<sample>.+):(?<field>#{SAMPLE_SUFFIXES.join('|')})$".freeze

    # suffix -> variant_calls field. "_extra" keeps the raw value in
    # variant_calls.format_fields; "_phase_gt" is consumed to set `phased`.
    SAMPLE_FIELDS = {
      "Zygosity"    => { "field" => "zygosity" },
      "GT_PostNorm" => { "field" => "genotype" },              # normalized raw GT (0/1)
      "Genotype"    => { "field" => "_extra" },                # allele-letter form
      "GT_PreNorm"  => { "field" => "_extra" },
      "DP"          => { "field" => "depth",            "type" => "integer" },
      "AD_REF"      => { "field" => "allele_depth_ref", "type" => "integer" },
      "AD_ALT"      => { "field" => "allele_depth_alt", "type" => "integer" },
      "GQ"          => { "field" => "genotype_quality", "type" => "integer" },
      "PL"          => { "field" => "phred_likelihoods" },
      "PhaseGT"     => { "field" => "_phase_gt" },
      "PhaseID"     => { "field" => "phase_set" }
    }.freeze

    # Stable (non-per-sample) columns. source column -> { role, field, type? }.
    COLUMNS = {
      # --- Locus (alleles) ------------------------------------------------------
      "#CHROM"      => { "role" => "locus", "field" => "chrom" },
      "start"       => { "role" => "locus", "field" => "pos",     "type" => "integer" },
      "end"         => { "role" => "locus", "field" => "end_pos", "type" => "integer" },
      "ref_allele"  => { "role" => "locus", "field" => "ref" },
      "alt_allele"  => { "role" => "locus", "field" => "alt" },
      "var_type"    => { "role" => "locus", "field" => "variant_class_hint" },

      # --- Site QC (run_variants) ----------------------------------------------
      "Original_VCFKEY" => { "role" => "site_qc", "field" => "original_key" },
      "MULTI_ALLELIC"   => { "role" => "site_qc", "field" => "multi_allelic", "type" => "boolean" },
      "FILTER"          => { "role" => "site_qc", "field" => "filter_status" },
      "DP"              => { "role" => "site_qc", "field" => "site_depth", "type" => "integer" },
      "FS"              => { "role" => "site_qc", "field" => "fs", "type" => "float" },
      "QD"              => { "role" => "site_qc", "field" => "qd", "type" => "float" },
      "MQ"              => { "role" => "site_qc", "field" => "mq", "type" => "float" },
      "GQ_MEAN"         => { "role" => "site_qc", "field" => "gq_mean", "type" => "float" },
      "MQRankSum"       => { "role" => "site_qc", "field" => "mq_rank_sum", "type" => "float" },
      "ReadPosRankSum"  => { "role" => "site_qc", "field" => "read_pos_rank_sum", "type" => "float" },
      "VQSLOD"          => { "role" => "site_qc", "field" => "vqslod", "type" => "float" },
      "culprit"         => { "role" => "site_qc", "field" => "culprit" },

      # --- De novo (DeNovoGear) — derived + evidence ---------------------------
      "DNG_exact:PP_DNM" => { "role" => "derived", "field" => "pp_dnm", "type" => "float" },
      "DNG_confidence"   => { "role" => "derived", "field" => "dng_confidence" },
      "DNG_exact:key"         => { "role" => "annotation", "field" => "dng_exact_key" },
      "DNG_exact:RD_DAD"      => { "role" => "annotation", "field" => "dng_exact_rd_dad", "type" => "integer" },
      "DNG_exact:RD_MOM"      => { "role" => "annotation", "field" => "dng_exact_rd_mom", "type" => "integer" },
      "DNG_exact:RD_PROBAND"  => { "role" => "annotation", "field" => "dng_exact_rd_proband", "type" => "integer" },
      "DNG_exact:NULL_CONFIG" => { "role" => "annotation", "field" => "dng_exact_null_config" },
      "DNG_exact:DNM_CONFIG"  => { "role" => "annotation", "field" => "dng_exact_dnm_config" },
      "DNG_region:key"         => { "role" => "annotation", "field" => "dng_region_key" },
      "DNG_region:RD_DAD"      => { "role" => "annotation", "field" => "dng_region_rd_dad", "type" => "integer" },
      "DNG_region:RD_MOM"      => { "role" => "annotation", "field" => "dng_region_rd_mom", "type" => "integer" },
      "DNG_region:RD_PROBAND"  => { "role" => "annotation", "field" => "dng_region_rd_proband", "type" => "integer" },
      "DNG_region:PP_DNM"      => { "role" => "annotation", "field" => "dng_region_pp_dnm", "type" => "float" },
      "DNG_region:NULL_CONFIG" => { "role" => "annotation", "field" => "dng_region_null_config" },
      "DNG_region:DNM_CONFIG"  => { "role" => "annotation", "field" => "dng_region_dnm_config" },

      # --- Consequence / region (ANNOVAR) — annotation --------------------------
      "typeseq"                 => { "role" => "annotation", "field" => "typeseq" },
      "typeseq_priority"        => { "role" => "annotation", "field" => "typeseq_priority" },
      "refseq_id"               => { "role" => "annotation", "field" => "refseq_id" },
      "aa_flag"                 => { "role" => "annotation", "field" => "aa_flag" },
      "effect"                  => { "role" => "annotation", "field" => "effect" },
      "effect_priority"         => { "role" => "annotation", "field" => "effect_priority" },
      "distance_spliceJunction" => { "role" => "annotation", "field" => "distance_splice_junction", "type" => "integer" },
      "gene_symbol"             => { "role" => "annotation", "field" => "gene_symbol" },
      "entrez_id"               => { "role" => "annotation", "field" => "entrez_id" },
      "gene_desc"               => { "role" => "annotation", "field" => "gene_desc" },
      "gene_type"               => { "role" => "annotation", "field" => "gene_type" },

      # --- Gene-level phenotype / constraint — annotation -----------------------
      "omim_id"                      => { "role" => "annotation", "field" => "omim_id" },
      "omim_phenotype"               => { "role" => "annotation", "field" => "omim_phenotype" },
      "MPO"                          => { "role" => "annotation", "field" => "mpo" },
      "HPO"                          => { "role" => "annotation", "field" => "hpo" },
      "CGD_disease"                  => { "role" => "annotation", "field" => "cgd_disease" },
      "CGD_inheritance"              => { "role" => "annotation", "field" => "cgd_inheritance" },
      "ExAc_mis_z"                   => { "role" => "annotation", "field" => "exac_mis_z", "type" => "float" },
      "ExAc_lof_z"                   => { "role" => "annotation", "field" => "exac_lof_z", "type" => "float" },
      "ExAc_pLI"                     => { "role" => "annotation", "field" => "exac_pli", "type" => "float" },
      "Clinvar_mis_pathogenic_count" => { "role" => "annotation", "field" => "clinvar_mis_pathogenic_count", "type" => "integer" },
      "Clinvar_mis_benign_count"     => { "role" => "annotation", "field" => "clinvar_mis_benign_count", "type" => "integer" },
      "Clinvar_lof_pathogenic_count" => { "role" => "annotation", "field" => "clinvar_lof_pathogenic_count", "type" => "integer" },
      "Clinvar_lof_benign_count"     => { "role" => "annotation", "field" => "clinvar_lof_benign_count", "type" => "integer" },
      "ACMG_disease"                 => { "role" => "annotation", "field" => "acmg_disease" },

      # --- ClinVar (variant-level) — annotation ---------------------------------
      "Clinvar_SIG"          => { "role" => "annotation", "field" => "clinvar_sig" },
      "Clinvar_SIG_ord"      => { "role" => "annotation", "field" => "clinvar_sig_ord", "type" => "integer" },
      "Clinvar_CLNREF"       => { "role" => "annotation", "field" => "clinvar_clnref" },
      "Clinvar_CLNACC"       => { "role" => "annotation", "field" => "clinvar_clnacc" },
      "Clinvar_ReviewStatus" => { "role" => "annotation", "field" => "clinvar_review_status" },
      "Clinvar_annovar"      => { "role" => "annotation", "field" => "clinvar_annovar" },

      # --- HGMD / COSMIC — annotation -------------------------------------------
      "HGMD_Accession" => { "role" => "annotation", "field" => "hgmd_accession" },
      "HGMD_type"      => { "role" => "annotation", "field" => "hgmd_type" },
      "HGMD_tag"       => { "role" => "annotation", "field" => "hgmd_tag" },
      "HGMD_Disease"   => { "role" => "annotation", "field" => "hgmd_disease" },
      "HGMD_PubmedId"  => { "role" => "annotation", "field" => "hgmd_pubmed_id" },
      "cosmic"         => { "role" => "annotation", "field" => "cosmic" },

      # --- Population frequency — annotation -------------------------------------
      "1000g_all" => { "role" => "annotation", "field" => "tgp_all", "type" => "float" },
      "1000g_eur" => { "role" => "annotation", "field" => "tgp_eur", "type" => "float" },
      "1000g_amr" => { "role" => "annotation", "field" => "tgp_amr", "type" => "float" },
      "1000g_eas" => { "role" => "annotation", "field" => "tgp_eas", "type" => "float" },
      "1000g_afr" => { "role" => "annotation", "field" => "tgp_afr", "type" => "float" },
      "1000g_sas" => { "role" => "annotation", "field" => "tgp_sas", "type" => "float" },
      "ExAC_Freq" => { "role" => "annotation", "field" => "exac_freq", "type" => "float" },
      "ExAC_AFR"  => { "role" => "annotation", "field" => "exac_afr", "type" => "float" },
      "ExAC_AMR"  => { "role" => "annotation", "field" => "exac_amr", "type" => "float" },
      "ExAC_EAS"  => { "role" => "annotation", "field" => "exac_eas", "type" => "float" },
      "ExAC_FIN"  => { "role" => "annotation", "field" => "exac_fin", "type" => "float" },
      "ExAC_NFE"  => { "role" => "annotation", "field" => "exac_nfe", "type" => "float" },
      "ExAC_OTH"  => { "role" => "annotation", "field" => "exac_oth", "type" => "float" },
      "ExAC_SAS"  => { "role" => "annotation", "field" => "exac_sas", "type" => "float" },
      "gnomAD_exome_ALL" => { "role" => "annotation", "field" => "gnomad_exome_all", "type" => "float" },
      "gnomAD_exome_AFR" => { "role" => "annotation", "field" => "gnomad_exome_afr", "type" => "float" },
      "gnomAD_exome_AMR" => { "role" => "annotation", "field" => "gnomad_exome_amr", "type" => "float" },
      "gnomAD_exome_ASJ" => { "role" => "annotation", "field" => "gnomad_exome_asj", "type" => "float" },
      "gnomAD_exome_EAS" => { "role" => "annotation", "field" => "gnomad_exome_eas", "type" => "float" },
      "gnomAD_exome_FIN" => { "role" => "annotation", "field" => "gnomad_exome_fin", "type" => "float" },
      "gnomAD_exome_NFE" => { "role" => "annotation", "field" => "gnomad_exome_nfe", "type" => "float" },
      "gnomAD_exome_OTH" => { "role" => "annotation", "field" => "gnomad_exome_oth", "type" => "float" },
      "gnomAD_exome_SAS" => { "role" => "annotation", "field" => "gnomad_exome_sas", "type" => "float" },
      "gnomAD_genome_ALL" => { "role" => "annotation", "field" => "gnomad_genome_all", "type" => "float" },
      "gnomAD_genome_AFR" => { "role" => "annotation", "field" => "gnomad_genome_afr", "type" => "float" },
      "gnomAD_genome_AMR" => { "role" => "annotation", "field" => "gnomad_genome_amr", "type" => "float" },
      "gnomAD_genome_ASJ" => { "role" => "annotation", "field" => "gnomad_genome_asj", "type" => "float" },
      "gnomAD_genome_EAS" => { "role" => "annotation", "field" => "gnomad_genome_eas", "type" => "float" },
      "gnomAD_genome_FIN" => { "role" => "annotation", "field" => "gnomad_genome_fin", "type" => "float" },
      "gnomAD_genome_NFE" => { "role" => "annotation", "field" => "gnomad_genome_nfe", "type" => "float" },
      "gnomAD_genome_OTH" => { "role" => "annotation", "field" => "gnomad_genome_oth", "type" => "float" },
      "dbsnp"        => { "role" => "annotation", "field" => "dbsnp" },
      "dbsnp_common" => { "role" => "annotation", "field" => "dbsnp_common" },
      "dbsnp_region" => { "role" => "annotation", "field" => "dbsnp_region" },
      "dbsnp_wind"   => { "role" => "annotation", "field" => "dbsnp_wind" },

      # --- In-silico predictors — annotation ------------------------------------
      "sift_score"    => { "role" => "annotation", "field" => "sift_score", "type" => "float" },
      "PROVEAN_score" => { "role" => "annotation", "field" => "provean_score", "type" => "float" },
      "polyphen_score" => { "role" => "annotation", "field" => "polyphen_score", "type" => "float" },
      "ma_score"      => { "role" => "annotation", "field" => "mutationassessor_score", "type" => "float" },
      "mt_score"      => { "role" => "annotation", "field" => "mutationtaster_score", "type" => "float" },
      "intervar"      => { "role" => "annotation", "field" => "intervar" },
      "CADD_Raw"      => { "role" => "annotation", "field" => "cadd_raw", "type" => "float" },
      "CADD_phred"    => { "role" => "annotation", "field" => "cadd_phred", "type" => "float" },
      "primateAI"     => { "role" => "annotation", "field" => "primateai", "type" => "float" },

      # --- Conservation — annotation --------------------------------------------
      "phylopPMam"          => { "role" => "annotation", "field" => "phylop_pmam", "type" => "float" },
      "phylopPMam_avg"      => { "role" => "annotation", "field" => "phylop_pmam_avg", "type" => "float" },
      "phylopVert100"       => { "role" => "annotation", "field" => "phylop_vert100", "type" => "float" },
      "phylopVert100_avg"   => { "role" => "annotation", "field" => "phylop_vert100_avg", "type" => "float" },
      "phastCons_placental" => { "role" => "annotation", "field" => "phastcons_placental", "type" => "float" },
      "gerp_elem"           => { "role" => "annotation", "field" => "gerp_elem" },
      "gerp_wgs"            => { "role" => "annotation", "field" => "gerp_wgs", "type" => "float" },

      # --- Protein / splice — annotation ----------------------------------------
      "pfam_annovar"             => { "role" => "annotation", "field" => "pfam" },
      "per_cds_affected"         => { "role" => "annotation", "field" => "per_cds_affected" },
      "per_transcripts_affected" => { "role" => "annotation", "field" => "per_transcripts_affected" },
      "spx_gene"                 => { "role" => "annotation", "field" => "spx_gene" },
      "spx_transcript"           => { "role" => "annotation", "field" => "spx_transcript" },
      "spx_exon_number"          => { "role" => "annotation", "field" => "spx_exon_number" },
      "spx_ss_dist"              => { "role" => "annotation", "field" => "spx_ss_dist", "type" => "integer" },
      "spx_wt_psi"               => { "role" => "annotation", "field" => "spx_wt_psi", "type" => "float" },
      "spx_sequence_event_type"  => { "role" => "annotation", "field" => "spx_sequence_event_type" },
      "spx_dpsi"                 => { "role" => "annotation", "field" => "spx_dpsi", "type" => "float" },
      "dbscSNV_ADA_SCORE"        => { "role" => "annotation", "field" => "dbscsnv_ada_score", "type" => "float" },
      "dbscSNV_RF_SCORE"         => { "role" => "annotation", "field" => "dbscsnv_rf_score", "type" => "float" },

      # --- Mappability — annotation ---------------------------------------------
      "SegDup" => { "role" => "annotation", "field" => "segdup" },
      "Repeat" => { "role" => "annotation", "field" => "repeat" }
    }.freeze

    # The canonical trio header, in file order — one representative sample block
    # (proband C, mother M, father F) expanded from SAMPLE_SUFFIXES. Used to compute
    # the stored column_signature at seed time. Signature collapses sample columns to
    # suffixes, so the exact sample names here do not affect the result.
    SAMPLE_BLOCK_ORDER = %w[
      Zygosity Genotype DP AD_REF AD_ALT GQ PL GT_PostNorm GT_PreNorm PhaseGT PhaseID
    ].freeze

    # The canonical trio header, in file order — one representative sample block per
    # member — used to compute the stored column_signature at seed time. Signature
    # collapses sample columns to suffixes, so the exact names here do not matter.
    def self.canonical_columns
      pre = [
        "#CHROM", "start", "end", "ref_allele", "alt_allele", "var_type",
        "Original_VCFKEY", "MULTI_ALLELIC", "FILTER", "DP", "FS", "QD", "MQ",
        "GQ_MEAN", "MQRankSum", "ReadPosRankSum", "VQSLOD", "culprit"
      ]
      samples = %w[NEWGS01_C_00_0001 NEWGS01_M_00_0002 NEWGS01_F_00_0003].flat_map do |s|
        SAMPLE_BLOCK_ORDER.map { |suffix| "#{s}:#{suffix}" }
      end
      post = COLUMNS.keys - pre
      pre + samples + post
    end

    def self.mapping
      {
        "columns"               => COLUMNS,
        "sample_fields"         => SAMPLE_FIELDS,
        "sample_column_pattern" => SAMPLE_PATTERN
      }
    end

    # Idempotent upsert of the profile. Called by the seed rake task and by specs.
    def self.upsert!
      signature = AnnotationProfile.signature_for(canonical_columns, sample_pattern: SAMPLE_PATTERN)
      profile = AnnotationProfile.find_or_initialize_by(key: KEY, version: VERSION)
      profile.update!(
        column_signature: signature,
        mapping: mapping,
        notes: "The Centre for Applied Genomics ANNOVAR annotated-table format (VCF -> ~160-col TSV)."
      )
      profile
    end
  end
end
