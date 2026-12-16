require "rails_helper"
require "tmpdir"

# The ClinVar sidecars are 11 M rows between them, so what the loader keeps per row
# is the difference between a few hundred MB and several GB. These pin the trim:
# the columns something reads are stored, and the long free-text ones are not.
RSpec.describe ReferenceKnowledgeLoader do
  around do |example|
    Dir.mktmpdir do |dir|
      @root = Pathname.new(dir)
      FileUtils.mkdir_p(@root.join("clinvar/tab_delimited"))
      example.run
    end
  end

  after { ReferenceKnowledgeSources.reset! }

  def loader
    described_class.new(
      sources: ReferenceKnowledgeSources.new(knowledge_root: @root.to_s, annotations_root: @root.to_s)
    )
  end

  def write_submissions(*rows)
    header = %w[
      VariationID ClinicalSignificance DateLastEvaluated Description SubmittedPhenotypeInfo
      ReportedPhenotypeInfo ReviewStatus CollectionMethod OriginCounts Submitter SCV
      SubmittedGeneSymbol ExplanationOfInterpretation SomaticClinicalImpact Oncogenicity
      ContributesToAggregateClassification
    ]
    body = rows.map { |row| header.map { |column| row.fetch(column, "-") }.join("\t") }
    text = ([ "##a leading comment", "##another", "##{header.join("\t")}" ] + body).join("\n") + "\n"
    path = @root.join("clinvar/tab_delimited/submission_summary.txt.gz")
    IO.popen([ "gzip", "-c" ], "r+") do |io|
      io.write(text)
      io.close_write
      path.binwrite(io.read)
    end
  end

  def write_citations(*lines)
    header = "#AlleleID\tVariationID\trs\tnsv\tcitation_source\tcitation_id\torganization_ids"
    @root.join("clinvar/tab_delimited/var_citations.txt").write(([ header ] + lines).join("\n") + "\n")
  end

  describe "clinvar_submissions" do
    it "keeps the columns something reads and drops the free text" do
      write_submissions(
        "VariationID" => "2", "ClinicalSignificance" => "Pathogenic",
        "DateLastEvaluated" => "May 15, 2017",
        "Description" => "a paragraph of submitter prose",
        "SubmittedPhenotypeInfo" => "the raw submitted string",
        "ReportedPhenotypeInfo" => "MONDO:0007947:Marfan syndrome",
        "ReviewStatus" => "criteria provided, single submitter",
        "CollectionMethod" => "clinical testing", "Submitter" => "Lab One",
        "SCV" => "SCV000804052", "SubmittedGeneSymbol" => "FBN1",
        "ExplanationOfInterpretation" => "several more paragraphs",
        "ContributesToAggregateClassification" => "yes"
      )

      loader.load!(%w[clinvar_submissions])
      record = ReferenceEvidenceRecord.find_by!(source: "clinvar_submission")

      expect(record.variation_id).to eq(2)
      expect(record.gene_symbol).to eq("FBN1")
      expect(record.classification).to eq("Pathogenic")
      expect(record.payload).to eq(
        "review_status" => "criteria provided, single submitter",
        "method" => "clinical testing",
        "submitter" => "Lab One",
        "condition" => "MONDO:0007947:Marfan syndrome",
        "contributes" => "yes",
        "last_evaluated" => "2017-05-15"
      )
      expect(record.payload.values.join).not_to include("paragraph", "raw submitted string")
    end

    # Stored ISO so the annotator can take a plain max() over the column.
    # "May 15, 2017" and "Feb 01, 2025" do not sort as strings.
    it "normalises the evaluation date and omits it when there is none" do
      write_submissions(
        { "VariationID" => "2", "ClinicalSignificance" => "Pathogenic",
          "DateLastEvaluated" => "Feb 01, 2025", "SCV" => "SCV1" },
        { "VariationID" => "2", "ClinicalSignificance" => "Benign",
          "DateLastEvaluated" => "-", "SCV" => "SCV2" },
        { "VariationID" => "2", "ClinicalSignificance" => "Benign",
          "DateLastEvaluated" => "not a date", "SCV" => "SCV3" }
      )

      loader.load!(%w[clinvar_submissions])
      dates = ReferenceEvidenceRecord.where(source: "clinvar_submission")
                                     .map { |r| r.payload["last_evaluated"] }

      expect(dates.compact).to eq([ "2025-02-01" ])
      expect(dates.size).to eq(3)
    end

    it "drops ClinVar's placeholder dash rather than storing it" do
      write_submissions(
        "VariationID" => "2", "ClinicalSignificance" => "Pathogenic",
        "ReviewStatus" => "no assertion criteria provided",
        "CollectionMethod" => "literature only", "Submitter" => "-",
        "ReportedPhenotypeInfo" => "-", "SCV" => "SCV1",
        "ContributesToAggregateClassification" => "no"
      )

      loader.load!(%w[clinvar_submissions])
      payload = ReferenceEvidenceRecord.find_by!(source: "clinvar_submission").payload

      expect(payload.keys).to match_array(%w[review_status method contributes])
    end
  end

  describe "clinvar_citations" do
    it "keeps only the citation source and id" do
      write_citations("15041\t2\t397704705\t\tPubMed\t20613862\t1,3,1012")

      loader.load!(%w[clinvar_citations])
      record = ReferenceEvidenceRecord.find_by!(source: "clinvar_citation")

      expect(record.variation_id).to eq(2)
      expect(record.payload).to eq("source" => "PubMed", "id" => "20613862")
    end
  end

  # OMIM's file layout with invented content: OMIM's data is licensed and is
  # never committed, so every MIM number, symbol and name here is made up.
  describe "omim_genemap" do
    def genemap_header = [
      "Chromosome", "Genomic Position Start", "Genomic Position End", "Cyto Location",
      "Computed Cyto Location", "MIM Number", "Gene/Locus And Other Related Symbols", "Gene Name",
      "Approved Gene Symbol", "Entrez Gene ID", "Ensembl Gene ID", "Comments", "Phenotypes",
      "Mouse Gene Symbol/ID"
    ]

    def write_genemap(*rows, header: genemap_header)
      lines = [ "# Copyright line", "# Generated: 2026-12-14", "# See end of file", "# #{header.join("\t")}" ]
      lines += rows.map do |row|
        header.map { |column| row.fetch(column, "") }.join("\t")
      end
      lines += [ "#", "# Documentation follows the table", "# 3 - the molecular basis is known" ]
      FileUtils.mkdir_p(@root.join("omim/current"))
      @root.join("omim/current/genemap2.txt").write(lines.join("\n") + "\n")
    end

    def gene(mim, symbol, phenotypes, entrez: "")
      { "MIM Number" => mim, "Approved Gene Symbol" => symbol, "Entrez Gene ID" => entrez,
        "Cyto Location" => "1p36.33", "Phenotypes" => phenotypes }
    end

    it "stores one record per gene and phenotype, with OMIM's qualifiers" do
      write_genemap(
        gene("999001", "TESTA",
             "Test syndrome A, 999101 (3), Autosomal dominant, Autosomal recessive; " \
             "?Provisional disorder, 999102 (3), Autosomal recessive; " \
             "{Susceptibility to testing}, 999103 (3), Autosomal dominant; " \
             "[Lab value trait], 999104 (3), Autosomal dominant; " \
             "Linkage disorder, 999105 (2), Autosomal dominant", entrez: "99001"),
        gene("999002", "", "Locus disorder, 999106 (2)"),
        gene("999003", "TESTC", "Same-number syndrome (4), Isolated cases"),
        gene("999004", "TESTD", "")
      )

      expect(loader.load!(%w[omim_genemap])).to eq("omim_genemap" => 6)
      records = ReferenceEvidenceRecord.where(source: "omim").index_by { |r| r.payload["phenotype"] }

      confirmed = records.fetch("Test syndrome A")
      expect(confirmed).to have_attributes(
        gene_symbol: "TESTA", gene_id: "NCBIGene:99001", disease_id: "OMIM:999101",
        classification: "molecular basis known", inheritance: "Autosomal dominant; Autosomal recessive"
      )
      expect(confirmed.payload).to include("gene_mim" => "999001", "mapping_key" => 3, "cyto" => "1p36.33")

      # Qualified links keep their inheritance for a reviewer but do not decide
      # the gene's mode, and a non-disease is no disease id.
      expect(records.transform_values(&:classification)).to include(
        "Provisional disorder" => "provisional", "Susceptibility to testing" => "susceptibility",
        "Lab value trait" => "non-disease", "Linkage disorder" => "linkage only"
      )
      expect(records.except("Test syndrome A", "Same-number syndrome").values.map(&:inheritance)).to all(be_nil)
      expect(records.fetch("Provisional disorder").payload["inheritance"]).to eq([ "Autosomal recessive" ])
      expect(records.fetch("Lab value trait").disease_id).to be_nil

      # A phenotype written without its own number shares the gene's.
      expect(records.fetch("Same-number syndrome")).to have_attributes(
        gene_symbol: "TESTC", disease_id: "OMIM:999003", classification: "contiguous gene syndrome",
        inheritance: "Isolated cases"
      )
      # A locus with no HGNC symbol can never match a variant's gene.
      expect(records).not_to have_key("Locus disorder")
      expect(ReferenceDataRelease.find_by!(source: "omim_genemap").version).to eq("2026-12-14")
    end

    it "refuses a file without the columns it reads" do
      write_genemap(gene("999001", "TESTA", "Test syndrome A, 999101 (3)"),
                    header: genemap_header - [ "Phenotypes" ])

      expect { loader.load!(%w[omim_genemap]) }
        .to raise_error(ReferenceKnowledgeSources::MissingSource, /no Phenotypes column/)
    end
  end

  # The 1.8 GB pairwise conflicts file is a self-join of the submission file, and
  # deriving conflict from the tally answers for every variation instead of only
  # the pre-computed pairs. Nothing should quietly reintroduce it.
  it "does not offer a conflicts source to load" do
    expect(described_class::ALL_SOURCES).not_to include("clinvar_conflicts")
    expect(ReferenceKnowledgeSources.new.files.keys).not_to include("clinvar_conflicts")
    expect { loader.load!(%w[clinvar_conflicts]) }
      .to raise_error(ReferenceKnowledgeSources::MissingSource, /unknown reference source/)
  end
end
