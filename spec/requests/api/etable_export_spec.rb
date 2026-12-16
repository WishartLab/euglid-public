require "rails_helper"

# The artifact that makes a run publishable (F10).
#
# The canonical results page could show a candidate list and produce no file at
# all. The roadmap identified eTables 2, 3 and 4 as "literally the output shape",
# and the thing that makes them worth generating rather than copying out of the
# browser is the receipt: a table of variants with no statement of what produced
# it is a claim nobody can check.
#
# The property guarded hardest here is the one F7 exists for. A curator's
# classification and the suggester's proposal are different kinds of statement,
# and an export that merged them would publish a suggestion as a finding.
RSpec.describe "eTable export", type: :request do
  include Devise::Test::IntegrationHelpers

  let(:reviewer) do
    User.create!(email: "curator@example.test", password: "correct-horse-battery-staple",
                 reviewer: true)
  end
  let(:job) { Job.create!(job_type: :vcf_file, status: :completed, user_id: reviewer.id) }
  let(:run) do
    AnalysisRun.create!(
      job: job, assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
      annotation_provider: AnalysisRun::PROVIDER_NATIVE, study_design: AnalysisRun::TRIO,
      joint_called: true, records_in: 9, records_loaded: 9, records_rejected: 0,
      pipeline_version: "test_v1", normalization_status: "normalized",
      phenotype_terms: %w[HP:0001250]
    )
  end
  let!(:proband) { run.samples.create!(name: "NEWGS01_C", ordinal: 0, pedigree_role: Sample::PROBAND) }

  def plant(pos:, payload:, inheritance: nil, surfaced: true)
    hash = Allele.canonical_hash(assembly_accession: run.assembly_accession,
                                 chromosome_accession: "NC_000002.12", pos: pos, ref: "C", alt: "T")
    allele = Allele.create!(assembly_accession: run.assembly_accession,
                            chromosome_accession: "NC_000002.12", chrom_label: "chr2", pos: pos,
                            end_pos: pos + (payload["cnv_kind"] ? 1_000 : 0), ref: "C", alt: "T",
                            allele_hash: hash, variant_class: Allele::SNV)
    RunVariant.create!(analysis_run: run, allele: allele, inheritance: inheritance,
                       first_pass_ordinal: surfaced ? 1 : nil,
                       first_pass_template: surfaced ? "rare_disease" : nil)
    AlleleAnnotation.create!(allele: allele, analysis_run: run,
                             source_key: AlleleAnnotation::NATIVE_SOURCE,
                             match_method: AlleleAnnotation::MATCH_INGEST, payload: payload)
    allele
  end

  let!(:snv) do
    plant(pos: 1_000, inheritance: RunVariant::DE_NOVO, payload: {
      "gene_symbol" => "SCN2A", "sift_pred" => "D", "polyphen2_hdiv_pred" => "D",
      "mutationtaster_pred" => "D", "revel_score" => 0.91, "gnomad_exome_all" => nil,
      "acmg_classification" => "likely_pathogenic", "acmg_criteria" => %w[PM2 PS2]
    })
  end
  let!(:cnv) do
    plant(pos: 2_000, payload: {
      "cnv_kind" => "loss", "cnv_gene_symbols" => "CELF4", "cnv_score" => 0.15,
      "cnv_classification" => "uncertain_significance",
      "cnv_population_frequency" => 0.002, "cnv_population_frequency_source" => "gnomad_sv",
      "cnv_clinvar_case_overlap_count" => 3, "cnv_clinvar_case_within_count" => 2,
      "cnv_score_sections" => { "1A" => { "points" => 0.0 }, "3A" => { "points" => 0.0 },
                                "5A" => { "points" => 0.15, "weight" => "4C" } }
    })
  end

  before do
    fs = FilterSet.create!(name: "strict", version: 1,
                           definition: { "field" => "qual", "op" => "gte", "value" => 50 })
    run.analysis_passes.create!(filter_set: fs, ordinal: 1, label: "Strict", template: "rare_disease",
                               variant_count: 2, new_variant_count: 2, evaluated_at: Time.current)
    sign_in reviewer
  end

  def get_export(**params)
    get "/api/analysis_runs/#{run.id}/export", params: params
  end

  def json = JSON.parse(response.body)

  describe "eTable 2 — the SNV table" do
    it "carries one row per surfaced sequence variant, not the copy-number call" do
      get_export(table: "etable2", format: "json")

      expect(json["rows"].size).to eq(1)
      expect(json["rows"].first).to include(
        "Patient ID" => "NEWGS01_C", "Gene" => "SCN2A", "SIFT" => "D",
        "Inheritance" => "de_novo"
      )
    end

    # The column shipped blank because ANNOVAR names a transcript per consequence
    # and has no opinion about which is canonical. MANE Select is what makes the
    # choice defensible, and it is the reason E12 was worth its infrastructure.
    it "names the MANE transcript and the report-grade HGVS once VEP has run" do
      AlleleAnnotation.find_by!(allele_id: snv.id, analysis_run_id: run.id)
                      .update!(payload: {
                        "gene_symbol" => "SCN2A",
                        "vep_mane_select" => "NM_001040142.2",
                        "vep_hgvsc" => "NM_001040142.2:c.2647A>C",
                        "vep_hgvsp" => "NP_001035232.1:p.Asn883His"
                      })

      get_export(table: "etable2", format: "json")
      row = json["rows"].first

      expect(row["Transcript"]).to eq("NM_001040142.2")
      expect(row["HGVS"]).to eq("NM_001040142.2:c.2647A>C NP_001035232.1:p.Asn883His")
    end

    # The whole reason F10 waited for F7. Two columns, never one.
    it "keeps the reviewer's classification and the suggester's apart" do
      get_export(table: "etable2", format: "json")
      row = json["rows"].first

      expect(row["Suggested classification"]).to eq("likely_pathogenic")
      expect(row["Suggested criteria"]).to eq("PM2, PS2")
      # Nobody has assessed it, and the column says so in words. Blank would read
      # as benign to anyone skimming a classification column.
      expect(row["ACMG Classification"]).to eq("not assessed")
      expect(row["ACMG criteria"]).to be_nil
    end

    it "prints the reviewer's call once one exists, and never overwrites it" do
      VariantAssessment.create!(allele_id: snv.id, analysis_run: run,
                                classification: VariantAssessment::PATHOGENIC,
                                criteria: %w[PVS1 PM2], author_user_id: reviewer.id,
                                rationale: "segregates", asserted_at: Time.current)

      get_export(table: "etable2", format: "json")
      row = json["rows"].first

      expect(row["ACMG Classification"]).to eq("pathogenic")
      expect(row["ACMG criteria"]).to eq("PVS1, PM2")
      expect(row["Reviewer"]).to eq("curator@example.test")
      # The suggestion is still there, still labelled, and still different.
      expect(row["Suggested classification"]).to eq("likely_pathogenic")
    end

    # A reader skimming the classification column cannot tell two-of-forty from
    # forty-of-forty, so the receipt says it outright.
    it "states on the receipt how many rows carry a human's call" do
      get_export(table: "etable2", format: "json")
      expect(json["receipt"]["rows_with_a_reviewer_assessment"]).to eq(0)

      VariantAssessment.create!(allele_id: snv.id, analysis_run: run,
                                classification: VariantAssessment::VUS, criteria: [],
                                author_user_id: reviewer.id, asserted_at: Time.current)
      get_export(table: "etable2", format: "json")
      expect(json["receipt"]["rows_with_a_reviewer_assessment"]).to eq(1)
    end
  end

  describe "eTable 3 — the CNV table" do
    it "carries the copy-number call and not the sequence variant" do
      get_export(table: "etable3", format: "json")

      expect(json["rows"].size).to eq(1)
      # POS is the padding base before the event, so the span and its length
      # start one base later, as the paper's eTable 3 writes them.
      expect(json["rows"].first).to include(
        "Gene" => "CELF4", "Position" => "chr2:2001-3000", "Variant" => "loss 1000 bp",
        "Population frequency" => 0.002, "Suggested score" => 0.15,
        "ClinGen sections" => "1A (+0.00), 3A (+0.00), 5A (+0.15)"
      )
    end

    # The JSON carried the new count and the delimited formats dropped it: their
    # header is CNV_COLUMNS, which did not name it (found on the 3 December check).
    it "writes every column it fills into the delimited header" do
      get_export(table: "etable3", format: "tsv")

      header = response.body.lines.find { |l| !l.start_with?("#") }.chomp.split("\t")
      expect(header).to eq(EtableExport::CNV_COLUMNS)
      expect(header).to include("ClinVar affected CNVs, same size or smaller", "ClinGen sections")
      row = response.body.lines.reject { |l| l.start_with?("#") }[1].chomp.split("\t")
      expect(row[header.index("ClinGen sections")]).to eq("1A (+0.00), 3A (+0.00), 5A (+0.15)")
      expect(row[header.index("ClinVar affected CNVs, same size or smaller")]).to eq("2")
    end

    # Section 4's candidates a curator can use: pathogenic ClinVar CNVs in
    # affected individuals over the same genes, the same size or smaller.
    it "counts the affected individuals' CNVs that are the same size or smaller" do
      get_export(table: "etable3", format: "json")

      expect(json["rows"].first["ClinVar affected CNVs, same size or smaller"]).to eq(2)
    end
  end

  describe "eTable 4 — the in-silico panel" do
    # Long rather than wide: which tools answered varies per variant, and a wide
    # table needs a column for every predictor whether or not any row used it.
    it "emits one row per variant per predictor that answered" do
      get_export(table: "etable4", format: "json")

      tools = json["rows"].map { |r| r["Tool"] }
      expect(tools).to contain_exactly("SIFT", "PolyPhen-2 HDIV", "MutationTaster", "REVEL")
      revel = json["rows"].find { |r| r["Tool"] == "REVEL" }
      # A threshold-only predictor has a score and no categorical call, and is not
      # rendered as though it had one.
      expect(revel["Score"]).to eq(0.91)
      expect(revel["Prediction"]).to be_nil
    end
  end

  describe "the receipt" do
    it "names what produced the table" do
      get_export(table: "etable2", format: "json")
      receipt = json["receipt"]

      expect(receipt).to include(
        "research_use_notice" => VariantResearchUse::HUMAN,
        "analysis_run" => run.id, "assembly" => Grch38Contigs::ASSEMBLY_ACCESSION,
        "pipeline_version" => "test_v1", "normalization_status" => "normalized",
        "scope" => "candidates", "phenotype_terms" => %w[HP:0001250]
      )
      expect(receipt["records"]).to eq({ "in" => 9, "loaded" => 9, "rejected" => 0 })
      expect(receipt["passes"].first["filter_set"]).to include("name" => "strict", "version" => 1)
      expect(receipt["passes"].first["filter_set"]["definition_hash"]).to be_present
    end

    # Separated from its table the first time somebody emails one of them.
    it "rides inside the delimited formats as a commented preamble" do
      get_export(table: "etable2", format: "tsv")

      lines = response.body.lines
      expect(lines.first).to start_with("#")
      expect(response.body).to include('"pipeline_version": "test_v1"')
      header = lines.find { |l| !l.start_with?("#") }
      expect(header.chomp.split("\t")).to eq(EtableExport::SNV_COLUMNS)
    end

    # A whole-genome header declares thousands of contigs the reference lacks;
    # naming each one buried the table under its own receipt.
    it "counts the header contigs outside the reference rather than listing thousands" do
      contigs = (1..3_341).map { |i| "HLA-A*01:#{i.to_s.rjust(5, '0')}" }
      run.update!(tool_versions: {
        "_normalize" => { "status" => "normalized_ref_checked",
                          "outside_reference" => { "contigs" => contigs, "input_records" => 0 } }
      })

      get_export(table: "etable2", format: "json")
      outside = json["receipt"]["tool_versions"]["_normalize"]["outside_reference"]
      expect(outside).to eq("contig_count" => 3_341, "contigs_first" => contigs.first(10),
                            "input_records" => 0)
      expect(json["receipt"]["tool_versions"]["_normalize"]["status"]).to eq("normalized_ref_checked")
      expect(run.reload.tool_versions.dig("_normalize", "outside_reference", "contigs").size).to eq(3_341)

      get_export(table: "etable2", format: "tsv")
      expect(response.body.lines.count { |l| l.start_with?("#") }).to be < 200
    end

    it "quotes a comma-bearing cell in CSV so the columns survive" do
      VariantAssessment.create!(allele_id: snv.id, analysis_run: run,
                                classification: VariantAssessment::PATHOGENIC,
                                criteria: %w[PVS1 PM2 PP3], author_user_id: reviewer.id,
                                asserted_at: Time.current)

      get_export(table: "etable2", format: "csv")

      expect(response.body).to include('"PVS1, PM2, PP3"')
    end
  end

  describe "guards" do
    it "refuses a table it does not publish" do
      get_export(table: "etable9", format: "json")

      expect(response).to have_http_status(:bad_request)
      expect(json["error"]).to include("etable9")
    end

    it "refuses a format it cannot write" do
      get_export(table: "etable2", format: "xlsx")

      expect(response).to have_http_status(:bad_request)
    end

    # An export is a read over a job's data and goes through the same guard as
    # every other one — a stranger must not be able to download a candidate list.
    it "is refused to someone who cannot read the run" do
      sign_out reviewer
      get_export(table: "etable2", format: "json")

      expect(response).to have_http_status(:not_found)
    end

    it "exports every variant, not only candidates, on request" do
      plant(pos: 3_000, surfaced: false, payload: { "gene_symbol" => "TTN" })

      get_export(table: "etable2", format: "json", scope: "all")

      expect(json["rows"].size).to eq(2)
      expect(json["receipt"]["scope"]).to eq("all")
    end
  end
end
