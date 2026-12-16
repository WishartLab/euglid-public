# The TCAG copy-number report: the table a lab receives back alongside the SNV
# table, built from ERDS and CNVnator run on the BAMs rather than from the VCF.
#
# **This is the format the published CNV methods filter on, and it had no ingest
# route.** EUGLID's copy-number path assumed an SV VCF; TCAG does not deliver one.
# So `newgs_cnv` could not exist, and the study's CNV findings could not be
# reproduced at all (F8).
#
# **What is attested and what is reconstructed.** The eMethods name five columns
# and they are the five the cascade filters on:
#
#   erds_50percOverlap      internal-cohort frequency, ERDS calls, 50% reciprocal
#                           overlap, type-matched
#   cnvnator_50percOverlap  the same for CNVnator
#   Gene_symbol             genes the call overlaps
#   Exon_symbol             exons the call overlaps
#   OMIM_Morbid             OMIM disease association for those genes
#
# Everything else here — the locus columns, the size, the per-sample block — is
# reconstructed from what any copy-number table must carry to be ingestible, and
# is marked below. Nobody on this project holds a specimen of the file. That is
# also why this profile matches on **required columns** rather than on a header
# signature (see AnnotationProfile.resolve): a signature is a fingerprint of a
# file somebody had, and pretending to one here would ship a profile that can
# never fire. The two `*_50percOverlap` columns appear in no other format, which
# is what makes the looser test safe.
#
# A CNV row has no REF and no ALT. AnnotatedTableIngester synthesises the symbolic
# spelling an SV VCF uses (`N` / `<DEL>`) from the type column, so the CNV scorer,
# the allele hash and the variant class see one representation either way.
module AnnotationProfiles
  module TcagCnv
    KEY     = "tcag_cnv".freeze
    VERSION = 1

    SAMPLE_SUFFIXES = %w[Zygosity CN Genotype].freeze
    SAMPLE_PATTERN = "^(?<sample>.+):(?<field>#{SAMPLE_SUFFIXES.join('|')})$".freeze

    SAMPLE_FIELDS = {
      "Zygosity" => { "field" => "zygosity" },
      "Genotype" => { "field" => "genotype" },
      # Copy number is not a genotype and there is no canonical column for it, so
      # it rides in variant_calls.format_fields rather than being coerced into one.
      "CN"       => { "field" => "_extra" }
    }.freeze

    # The five the published methods name. A header carrying all of these is a
    # TCAG CNV report; a header carrying none of them is not, whatever else it has.
    REQUIRED_COLUMNS = %w[
      erds_50percOverlap cnvnator_50percOverlap Gene_symbol Exon_symbol OMIM_Morbid
    ].freeze

    COLUMNS = {
      # --- Locus (reconstructed) -----------------------------------------------
      "#CHROM"   => { "role" => "locus", "field" => "chrom" },
      "start"    => { "role" => "locus", "field" => "pos",     "type" => "integer" },
      "end"      => { "role" => "locus", "field" => "end_pos", "type" => "integer" },
      # DEL/DUP, or the words. AnnotatedTableIngester turns it into <DEL>/<DUP>.
      "cnv_type" => { "role" => "locus", "field" => "variant_class_hint" },

      # --- Internal cohort frequency (attested) ---------------------------------
      # The paper's own internal database: parents sequenced by the same lab, at
      # 50% reciprocal overlap, type-matched. Not a population frequency and not
      # interchangeable with one — gnomAD-SV cannot substitute, because the whole
      # point of the filter is that a call recurring in *this lab's* parents is
      # more likely an artifact of this lab's pipeline than a rare event.
      "erds_50percOverlap"     => { "role" => "annotation", "field" => "erds_internal_frequency",     "type" => "float" },
      "cnvnator_50percOverlap" => { "role" => "annotation", "field" => "cnvnator_internal_frequency", "type" => "float" },

      # --- Gene context (attested) ----------------------------------------------
      # `gene_symbol`, not a cnv-prefixed name, deliberately: it is the field gene
      # evidence, the phenotype match and the ACMG suggester already read, so a
      # CNV row ingested here picks all three up without another mapping.
      "Gene_symbol" => { "role" => "annotation", "field" => "gene_symbol" },
      "Exon_symbol" => { "role" => "annotation", "field" => "exon_symbol" },
      "OMIM_Morbid" => { "role" => "annotation", "field" => "omim_morbid" },

      # --- Reconstructed context ------------------------------------------------
      "size"          => { "role" => "annotation", "field" => "cnv_size", "type" => "integer" },
      # `cnv_state` carries loss/gain — the exact vocabulary ClingenCnvScore's
      # `cnv_kind` uses — and is deliberately **not** mapped to it. `cnv_kind` is
      # the flag that says the structural catalogs were consulted, and
      # ClingenCnvRunAnnotator refuses to score without it precisely so that a
      # payload with no overlap evidence cannot be handed section 1B ("contains no
      # genes", worth -0.60) on evidence nobody gathered. A TCAG CNV report never
      # goes through that source, so writing `cnv_kind` here would turn a correct
      # skip into a confident wrong score on every row.
      "cnv_state"     => { "role" => "annotation", "field" => "cnv_state" },
      "num_exon"      => { "role" => "annotation", "field" => "exon_count", "type" => "integer" },
      "gene_egID"     => { "role" => "annotation", "field" => "gene_entrez_id" },
      "DGV_percFreq"  => { "role" => "annotation", "field" => "dgv_frequency", "type" => "float" },
      "algorithm"     => { "role" => "annotation", "field" => "cnv_caller" }
    }.freeze

    def self.canonical_columns
      pre = [ "#CHROM", "start", "end", "cnv_type", "size" ]
      samples = %w[NEWGS01_C NEWGS01_M NEWGS01_F].flat_map do |s|
        SAMPLE_SUFFIXES.map { |suffix| "#{s}:#{suffix}" }
      end
      pre + samples + (COLUMNS.keys - pre)
    end

    def self.mapping
      {
        "columns"               => COLUMNS,
        "sample_fields"         => SAMPLE_FIELDS,
        "sample_column_pattern" => SAMPLE_PATTERN,
        "required_columns"      => REQUIRED_COLUMNS
      }
    end

    def self.upsert!
      signature = AnnotationProfile.signature_for(canonical_columns, sample_pattern: SAMPLE_PATTERN)
      profile = AnnotationProfile.find_or_initialize_by(key: KEY, version: VERSION)
      profile.update!(
        column_signature: signature,
        mapping: mapping,
        notes: "TCAG copy-number report (ERDS + CNVnator on BAMs). Matched on the five " \
               "columns the NeWGS eMethods name; the rest of the map is reconstructed."
      )
      profile
    end
  end
end
