require "rails_helper"
require "tmpdir"

# X2: the suggester scored against expert panels, by class and by criterion,
# with the two ClinVar-reading criteria kept out of the class.
RSpec.describe AcmgConcordance do
  let(:run) do
    job = Job.create!(job_type: :vcf_file, status: :completed)
    AnalysisRun.create!(job: job, assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
                        annotation_provider: AnalysisRun::PROVIDER_NATIVE, study_design: AnalysisRun::SINGLETON)
  end

  def plant(pos, caid, payload)
    hash = Allele.canonical_hash(assembly_accession: run.assembly_accession, chromosome_accession: "NC_000017.11",
                                 pos: pos, ref: "C", alt: "T")
    allele = Allele.create!(assembly_accession: run.assembly_accession, chromosome_accession: "NC_000017.11",
                            chrom_label: "chr17", pos: pos, end_pos: pos, ref: "C", alt: "T",
                            allele_hash: hash, variant_class: Allele::SNV)
    RunVariant.create!(analysis_run: run, allele: allele, extra: { "CAID" => caid })
    AlleleAnnotation.create!(allele: allele, analysis_run: run, source_key: AlleleAnnotation::NATIVE_SOURCE,
                             match_method: AlleleAnnotation::MATCH_INGEST, payload: payload)
  end

  def evidence(**codes) = codes.transform_keys(&:to_s).transform_values { |s| { "strength" => s.to_s } }

  it "scores classes without PP5 and BP6, and each criterion against the panel" do
    plant(1, "CA1", { "acmg_classification" => "pathogenic", "acmg_criteria" => %w[PVS1 PM4 PM2 PP5],
                      "acmg_evidence" => evidence(PVS1: :very_strong, PM4: :moderate, PM2: :supporting, PP5: :supporting) })
    plant(2, "CA2", { "acmg_classification" => "likely_benign", "acmg_criteria" => %w[BP4 BP6],
                      "acmg_evidence" => evidence(BP4: :supporting, BP6: :supporting) })
    plant(3, "CA3", {})
    Dir.mktmpdir do |dir|
      path = File.join(dir, "curations.jsonl")
      File.write(path, [
        { caid: "CA1", assertion: "pathogenic", met: [ %w[PVS1 very_strong], %w[PM2 supporting], %w[PS3 strong] ], not_met: [] },
        { caid: "CA2", assertion: "likely_benign", met: [ %w[BS1 strong], %w[BP4 supporting] ], not_met: [] },
        { caid: "CA3", assertion: "uncertain_significance", met: [ %w[PM2 supporting] ], not_met: [ %w[PP3 supporting] ] },
        { caid: "CA9", assertion: "benign", met: [ %w[BA1 very_strong] ], not_met: [] }
      ].map(&:to_json).join("\n") + "\n")

      result = described_class.new(run, path).score

      expect(result).to include("curations" => 4, "curated_alleles" => 4, "alleles_in_run" => 3)
      klass = result["class"]
      # Without PP5: PVS1 + PM4 + PM2_Supporting is still pathogenic (11 points);
      # without BP6, BP4 alone is likely benign on the points scale (-1).
      expect(klass.dig("matrix", "pathogenic", "pathogenic")).to eq(1)
      expect(klass.dig("matrix", "likely_benign", "likely_benign")).to eq(1)
      expect(klass.dig("matrix", "uncertain_significance", "uncertain_significance")).to eq(1)
      expect(klass["exact"]).to eq(1.0)
      expect(klass.dig("boundaries", "pathogenic_called_pathogenic_or_likely")).to eq(1.0)
      expect(result["class_with_clinvar_criteria"].dig("matrix", "likely_benign", "likely_benign")).to eq(1)

      expect(result.dig("criteria", "PVS1")).to include("suggested" => 1, "panel_met" => 1, "precision" => 1.0,
                                                        "recall" => 1.0, "same_strength" => 1.0)
      expect(result.dig("criteria", "PM2")).to include("panel_met" => 2, "recall" => 0.5)
      expect(result.dig("circular_criteria", "PP5")).to include("suggested" => 1)
      expect(result["not_computed"]).to eq("PS3" => 1)
    end
  end

  it "validates what is published to /validation" do
    expect { VariantValidationReport.validate!({ "schema_version" => 1 }) }.to raise_error(ArgumentError)
  end
end
