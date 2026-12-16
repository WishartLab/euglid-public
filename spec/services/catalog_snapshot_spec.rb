require "rails_helper"

# A table of variants that cannot be tied to the data behind it is not checkable,
# and "checkable" is the whole point of the receipt. It already named the filter
# sets, their definition hashes and the pipeline version — what the code was — and
# said nothing about the catalogs, which is the half that changes underneath.
RSpec.describe CatalogSnapshot do
  let(:run) do
    job = Job.create!(job_type: :vcf_file, status: :completed)
    AnalysisRun.create!(job: job, assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
                        annotation_provider: AnalysisRun::PROVIDER_NATIVE,
                        study_design: AnalysisRun::SINGLETON,
                        tool_versions: annotate_receipt)
  end

  let(:annotate_receipt) do
    { "_annotate" => {
      "cache" => { "snapshot" => "v1:abc123", "alleles_served" => 40, "alleles_derived" => 10 },
      "sources" => {
        "gnomad_exomes" => { "status" => "ok", "catalog" => "all 24 contigs" },
        "consequence" => { "status" => "ok", "catalog" => "ANNOVAR hg38_refGeneWithVer" },
        "vep" => { "status" => "unavailable", "reason" => "VEP cache is not extracted" }
      }
    } }
  end

  describe "file-backed catalogs" do
    it "names what each source actually read" do
      snapshot = described_class.for(run)

      expect(snapshot["annotation_sources"]["gnomad_exomes"]).to eq("all 24 contigs")
      expect(snapshot["annotation_sources"]["consequence"]).to eq("ANNOVAR hg38_refGeneWithVer")
    end

    it "says why a source has no catalog rather than omitting it" do
      # A missing field and an empty one are different, and this is where the
      # difference is written down.
      expect(described_class.for(run)["annotation_sources"]["vep"])
        .to eq("unavailable: VEP cache is not extracted")
    end

    it "carries the annotation snapshot, which is all a cached allele has" do
      # Where a run was served from the per-allele cache, no source looked at the
      # locus during this run at all; the fingerprint is the only statement of
      # which catalogs those payloads came from.
      expect(described_class.for(run)["annotation_snapshot"]).to eq("v1:abc123")
    end
  end

  describe "database-backed catalogs" do
    it "reports the load date and the row count together" do
      ClinvarProteinChange.create!(gene_symbol: "PPP2R5D", protein_position: 198,
                                   ref_aa: "E", alt_aa: "K", classification: "pathogenic",
                                   variation_id: 1)

      loaded = described_class.for(run)["loaded"]["clinvar_protein_changes"]
      expect(loaded["rows"]).to eq(1)
      # A date without a count cannot distinguish a full load from a truncated one.
      expect(Time.iso8601(loaded["loaded_at"])).to be_within(60).of(Time.current)
    end

    it "omits a catalog that was never loaded rather than reporting it empty" do
      # An unloaded catalog has no version to state. Reporting it with zero rows
      # would read as "loaded, and empty", which is a different fact.
      expect(described_class.for(run)["loaded"].to_h).not_to have_key("protein_features")
    end
  end

  describe "reference knowledge" do
    it "dates each source separately" do
      # HPO's gene-phenotype annotations and ClinGen's dosage ratings load
      # separately; a reader asking how old PP4's evidence is wants the first, not
      # the newest of both.
      ReferenceEvidenceRecord.create!(source: "hpo_gene_phenotype", record_key: "SCN2A:HP:0001250",
                                      gene_symbol: "SCN2A", phenotype_id: "HP:0001250")
      ReferenceEvidenceRecord.create!(source: "clingen_dosage", record_key: "SCN2A",
                                      gene_symbol: "SCN2A")

      knowledge = described_class.for(run)["reference_knowledge"]
      expect(knowledge.keys).to contain_exactly("hpo_gene_phenotype", "clingen_dosage")
      expect(knowledge["hpo_gene_phenotype"]["rows"]).to eq(1)
    end
  end

  describe "releases (X4)" do
    let(:annotate_receipt) do
      {
        "_annotate" => { "sources" => {
          "gnomad_exomes" => { "status" => "ok", "catalog" => "all 24 contigs", "release" => "gnomAD v4.1.1 exomes" }
        } },
        "_clinvar" => { "status" => "complete", "release" => { "version" => "2026-08-04" } },
        "_gene_evidence" => { "status" => "complete",
                              "releases" => { "mondo" => { "version" => "releases/2026-08-04" } } },
        "_protein_features" => { "status" => "complete" },
        "_clinvar_protein" => { "status" => "skipped", "reason" => "no index" }
      }
    end

    it "reports the release each stage stamped when it ran" do
      releases = described_class.for(run)["releases"]

      expect(releases).to include("clinvar" => "2026-08-04", "mondo" => "releases/2026-08-04")
      # An older run says it predates the stamping rather than borrowing today's.
      expect(releases["protein_features"]).to eq(described_class::PREDATES_STAMPING)
      # A stage that did not run read no release.
      expect(releases).not_to have_key("clinvar_protein")
    end

    it "is not rewritten by a later reload" do
      ReferenceDataRelease.record!(source: "clinvar", version: "2026-10-20", record_count: 1, sha256: "a" * 64)

      expect(described_class.for(run)["releases"]["clinvar"]).to eq("2026-08-04")
    end

    it "puts each file-backed source's release beside its catalog" do
      expect(described_class.for(run)["annotation_sources"]["gnomad_exomes"])
        .to eq("gnomAD v4.1.1 exomes — all 24 contigs")
    end
  end

  it "is on the eTable receipt, which is the reason it exists" do
    receipt = EtableExport.new(run).table("etable2").receipt

    expect(receipt["catalogs"]["annotation_sources"]["gnomad_exomes"]).to eq("all 24 contigs")
    expect(receipt["catalogs"]["annotation_snapshot"]).to eq("v1:abc123")
  end
end
