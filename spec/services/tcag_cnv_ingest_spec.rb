require "rails_helper"

# The published CNV methods, from a file to a pass count (F8).
#
# Two things had to be true before `newgs_cnv` could exist and neither was. TCAG
# delivers copy-number calls as a separate table built from ERDS and CNVnator on
# the BAMs — not as an SV VCF, which is what EUGLID's whole CNV path assumed — and
# a row in that table has no REF and no ALT, so `AnnotatedTableIngester` rejected
# every one of them for "missing locus". The study's actual CNV input had no
# ingest route at all.
#
# **The fixture is constructed, and says so.** Nobody on this project holds a real
# TCAG CNV report. The two top rows are the study's own published CNVs at their
# published coordinates (eTable 3 — CELF4 18q12.2, ASTN1 1q25.2); the rest are
# built to exercise one predicate each. Columns outside the five the eMethods name
# are reconstructed from what any copy-number table must carry.
RSpec.describe "TCAG copy-number ingest" do
  let(:fixture) { Rails.root.join("spec/fixtures/variants/tcag_cnv_slice.tsv").to_s }
  let(:run) do
    job = Job.create!(job_type: :annotated_table, status: :running, genome_file_path: fixture)
    AnnotatedTableIngester.new(job).ingest!
  end

  before { AnnotationProfiles::TcagCnv.upsert! }

  def allele_for(symbol)
    AlleleAnnotation.where(analysis_run_id: run.id)
                    .find { |a| a.payload["gene_symbol"] == symbol }
  end

  describe "recognising the format" do
    # A signature is a fingerprint of a file somebody had. Nobody has this one, so
    # the profile declares the five columns without which its mapping means
    # nothing and matches a header containing all of them.
    it "resolves by required columns rather than an exact header signature" do
      header = File.open(fixture, &:gets).chomp.split("\t")

      profile = AnnotationProfile.resolve(header)

      expect(profile.key).to eq("tcag_cnv")
      expect(profile.matches?(header)).to be(false)     # not the signature route
      expect(profile.satisfied_by?(header)).to be(true)
    end

    # The looser route must not be able to claim a header the strict one knows.
    it "never wins a header another profile matches exactly" do
      AnnotationProfiles::TcagAnnovar.upsert!
      header = AnnotationProfiles::TcagAnnovar.canonical_columns

      expect(AnnotationProfile.resolve(header).key).to eq("tcag_annovar")
    end

    it "matches nothing when its required columns are absent" do
      expect(AnnotationProfile.resolve(%w[#CHROM start end cnv_type])).to be_nil
    end
  end

  describe "a row with no alleles" do
    # The rejection that made the published methods unreachable. A copy-number
    # call is a span and a direction; it has no REF and no ALT to report.
    it "ingests instead of rejecting for a missing locus" do
      expect(run.records_in).to eq(6)
      expect(run.records_loaded).to eq(6)
      expect(run.records_rejected).to eq(0)
    end

    # The symbolic spelling an SV VCF uses, so the variant class, the allele hash
    # and anything reading ALT see one representation whichever route the call
    # arrived by.
    it "synthesises the VCF spelling from the type column" do
      deletion = run.alleles.find_by(pos: 34_699_615)
      duplication = run.alleles.find_by(pos: 178_525_989)

      expect([ deletion.ref, deletion.alt ]).to eq([ "N", "<DEL>" ])
      expect(deletion.variant_class).to eq(Allele::DEL)
      expect(deletion.end_pos).to eq(34_836_543)
      expect(duplication.alt).to eq("<DUP>")
      expect(duplication.variant_class).to eq(Allele::DUP)
    end

    it "maps the five published columns onto canonical fields" do
      payload = allele_for("CELF4").payload

      expect(payload).to include(
        "gene_symbol" => "CELF4", "exon_symbol" => "CELF4_exon1",
        "erds_internal_frequency" => 0.0, "cnvnator_internal_frequency" => 0.0
      )
      # A blank OMIM cell is absent, not empty — which is what makes "remove
      # blanks" expressible as `present`.
      expect(payload).not_to have_key("omim_morbid")
    end

    it "publishes the fields so the cascade can name them" do
      expect(run.available_fields)
        .to include("gene_symbol", "exon_symbol", "omim_morbid",
                    "erds_internal_frequency", "cnvnator_internal_frequency")
    end
  end

  describe "the published cascade over it" do
    def matched(ordinal, passes)
      ids = passes[ordinal - 1][:filter_set]
      FilterSetEvaluator.new(run, ids.definition).evaluate
    end

    let(:passes) { FilterTemplates.fetch("newgs_cnv").upsert! }

    # Pass 1: rare in the lab's own parents by both callers, in a gene, over an
    # exon. TTN fails on frequency (0.31/0.28 against a 0.1 ceiling) and NDE1
    # fails on the blank exon column.
    it "surfaces the rare exon-overlapping calls and nothing else" do
      result = matched(1, passes)

      expect(result).to be_evaluable
      genes = AlleleAnnotation.where(analysis_run_id: run.id,
                                     allele_id: RunVariant.where(id: result.matched_ids)
                                                          .select(:allele_id))
                              .map { |a| a.payload["gene_symbol"] }
      expect(genes).to match_array(%w[CELF4 ASTN1 CFTR DMD])
    end

    # Pass 2 reads the report's own OMIM_Morbid column, as published. TTN is in
    # OMIM but fails on frequency; CELF4 and ASTN1 have a blank OMIM cell. Version
    # 1 named `disease_ids`, which no TCAG table carries, and was unevaluable here.
    it "surfaces the rare calls in OMIM's morbid map, from the report's own column" do
      result = matched(2, passes)

      expect(result).to be_evaluable
      genes = AlleleAnnotation.where(analysis_run_id: run.id,
                                     allele_id: RunVariant.where(id: result.matched_ids)
                                                          .select(:allele_id))
                              .map { |a| a.payload["gene_symbol"] }
      expect(genes).to match_array(%w[CFTR NDE1 DMD])
    end

    # Pass 3 reads the compound-het stamp rather than re-deriving the pairing.
    # The column is always available — it is derived, never sourced — so the pass
    # evaluates and matches nothing until the deriver has run, which is a true
    # answer and a different one from "unevaluable".
    it "evaluates pass 3 and matches nothing before the derivation runs" do
      result = matched(3, passes)

      expect(result).to be_evaluable
      expect(result.matched_ids).to be_empty
    end

    it "matches the second hit once the stamp is there" do
      cftr = allele_for("CFTR")
      RunVariant.where(analysis_run_id: run.id, allele_id: cftr.allele_id)
                .update_all(comp_het_status: RunVariant::COMP_HET_UNPHASED)

      result = matched(3, passes)

      expect(result.matched_ids.size).to eq(1)
    end
  end
end
