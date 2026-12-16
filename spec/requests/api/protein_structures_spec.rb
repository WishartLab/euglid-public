require "rails_helper"

# The evidence panel's structure card over the wire: when a candidate's residue
# is sent to the bioservice, what comes back, and what is refused and why.
RSpec.describe "Protein structures", type: :request do
  let(:job) { Job.create!(job_type: :vcf_file, status: :completed, claim_digest: claim_as!) }
  let(:run) do
    AnalysisRun.create!(job: job, assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
                        annotation_provider: AnalysisRun::PROVIDER_NATIVE, study_design: AnalysisRun::TRIO)
  end
  let(:protein) { "MSTVLKQRAPEGHWYTCDFINMSTVLKQRAPEGHWYTCDFIN*" }
  let!(:gene) do
    create(:gene, symbol: "ITCH", chromosome_accession: "NC_000020.11", protein_sequence: protein,
                  transcript_accession: "NM_031483.7", protein_accession: "NP_113671.3",
                  uniprot_accession: "Q96J02", uniprot_isoform: "Q96J02-2")
  end
  let(:coding) do
    { "gene_symbol" => "ITCH", "protein_position" => 7, "protein_ref" => "Leu", "protein_alt" => "Pro",
      "protein_transcript" => "NM_031483.7", "protein_transcript_basis" => "MANE Select",
      "vep_consequence" => "missense_variant" }
  end
  let(:resolved) do
    {
      "uniprot_accession" => "Q96J02", "uniprot_isoform" => "Q96J02-2", "position" => 7,
      "sequence_md5" => "abc",
      "structures" => [
        { "tier" => "experimental", "source" => "pdb", "id" => "2NQ3", "chain" => "A",
          "file" => "pdb/2nq3/entry.cif", "pae_file" => nil, "residue" => { "label_seq_id" => 25 } },
        { "tier" => "predicted", "source" => "afdb", "id" => "AF-Q96J02-2-F1", "chain" => "A",
          "file" => "afdb/AF-Q96J02-2-F1-v6/model.cif", "pae_file" => "afdb/AF-Q96J02-2-F1-v6/pae.json",
          "residue" => { "label_seq_id" => 7, "plddt" => 96.4, "interpretable" => true } }
      ],
      "superposition" => { "fixed" => "2NQ3", "moving" => "AF-Q96J02-2-F1", "matrix" => Array.new(16, 0.0) },
      "unavailable" => [], "notes" => []
    }
  end

  def plant(payload, chromosome: "NC_000020.11", in_run: run)
    allele = Allele.create!(assembly_accession: in_run.assembly_accession, chromosome_accession: chromosome,
      chrom_label: "chr20", pos: 1000, end_pos: 1000, ref: "T", alt: "C", variant_class: Allele::SNV,
      allele_hash: Allele.canonical_hash(assembly_accession: in_run.assembly_accession,
                                         chromosome_accession: chromosome, pos: 1000, ref: "T", alt: "C"))
    RunVariant.create!(analysis_run: in_run, allele: allele, first_pass_ordinal: 1,
                       first_pass_template: FilterTemplates::DEFAULT)
    AlleleAnnotation.create!(allele: allele, analysis_run: in_run, source_key: AlleleAnnotation::NATIVE_SOURCE,
                             payload: payload)
    allele
  end

  def structure_of(allele, in_run: run) = get("/api/analysis_runs/#{in_run.id}/variants/#{allele.id}/structure")
  def body = JSON.parse(response.body)

  describe "GET /api/analysis_runs/:id/variants/:allele_id/structure" do
    it "sends the stored protein and residue, and answers with same-origin file URLs" do
      allele = plant(coding)
      expect(BioServiceClient).to receive(:resolve_structure).with(
        uniprot_accession: "Q96J02", uniprot_isoform: "Q96J02-2", sequence: protein, position: 7, ref_aa: "Leu"
      ).and_return(resolved)

      structure_of(allele)

      expect(response).to have_http_status(:ok)
      expect(body["status"]).to eq("resolved")
      expect(body["variant"]).to include("position" => 7, "ref" => "Leu", "alt" => "Pro",
                                         "consequence" => "missense_variant", "transcript_basis" => "MANE Select")
      expect(body["gene"]).to include("symbol" => "ITCH", "uniprot_accession" => "Q96J02", "protein_length" => 42)
      expect(body["structures"].map { |s| s["url"] })
        .to eq([ "/api/structures/pdb/2nq3/entry.cif", "/api/structures/afdb/AF-Q96J02-2-F1-v6/model.cif" ])
      expect(body["structures"].last["pae_url"]).to eq("/api/structures/afdb/AF-Q96J02-2-F1-v6/pae.json")
      expect(body["superposition"]).to include("fixed" => "2NQ3")
      expect(body).not_to have_key("sequence_md5")
    end

    it "is refused for a run that is not the reader's, as if it did not exist" do
      stranger = AnalysisRun.create!(job: Job.create!(job_type: :vcf_file, status: :completed),
                                     assembly_accession: run.assembly_accession,
                                     annotation_provider: AnalysisRun::PROVIDER_NATIVE, study_design: AnalysisRun::TRIO)
      allele = plant(coding, in_run: stranger)
      expect(BioServiceClient).not_to receive(:resolve_structure)

      structure_of(allele, in_run: stranger)

      expect(response).to have_http_status(:not_found)
    end

    it "is a 404 for an allele that is not one of the run's variants" do
      other_run = AnalysisRun.create!(job: job, assembly_accession: run.assembly_accession,
                                      annotation_provider: AnalysisRun::PROVIDER_NATIVE, study_design: AnalysisRun::TRIO)
      allele = plant(coding, in_run: other_run)

      structure_of(allele)

      expect(response).to have_http_status(:not_found)
    end

    it "says why when the variant has no residue, without asking the bioservice" do
      allele = plant({ "gene_symbol" => "ITCH", "vep_consequence" => "intron_variant" })
      expect(BioServiceClient).not_to receive(:resolve_structure)

      structure_of(allele)

      expect(body).to include("status" => "no_residue", "structures" => [])
      expect(body["reason"]).to include("outside a coding sequence")
    end

    it "refuses a residue numbered on a transcript other than the stored protein's" do
      allele = plant(coding.merge("protein_transcript" => "NM_001257138.2",
                                  "protein_transcript_basis" => "lowest-numbered refGene transcript"))
      expect(BioServiceClient).not_to receive(:resolve_structure)

      structure_of(allele)

      expect(body["status"]).to eq("other_transcript")
      expect(body["reason"]).to include("NM_001257138.2", "NM_031483.7", "different residue")
    end

    it "accepts the stored transcript under another version" do
      allele = plant(coding.merge("protein_transcript" => "NM_031483.6"))
      expect(BioServiceClient).to receive(:resolve_structure).and_return(resolved)

      structure_of(allele)

      expect(body["status"]).to eq("resolved")
    end

    it "says so when the gene has no stored protein on that chromosome" do
      allele = plant(coding, chromosome: "NC_000001.11")
      structure_of(allele)
      expect(body["status"]).to eq("no_protein")
    end

    it "says so when the gene joined no UniProt entry" do
      gene.update!(uniprot_accession: nil, uniprot_isoform: nil)
      allele = plant(coding)
      expect(BioServiceClient).not_to receive(:resolve_structure)

      structure_of(allele)

      expect(body["status"]).to eq("no_uniprot")
    end

    it "reports the bioservice's refusal when the variant and the protein disagree" do
      allele = plant(coding)
      allow(BioServiceClient).to receive(:resolve_structure)
        .and_raise(BioServiceClient::Error.new("HTTP 422", status: 422,
                                               detail: "our protein does not have Leu at residue 7"))

      structure_of(allele)

      expect(response).to have_http_status(:ok)
      expect(body).to include("status" => "mismatch", "reason" => "our protein does not have Leu at residue 7")
    end

    it "says so when no structure shows the residue" do
      allele = plant(coding)
      allow(BioServiceClient).to receive(:resolve_structure).and_return(
        resolved.merge("structures" => [], "superposition" => nil,
                       "notes" => [ "AlphaFold DB has no model of this protein." ])
      )

      structure_of(allele)

      expect(body).to include("status" => "no_structure", "structures" => [])
      expect(body["notes"]).to eq([ "AlphaFold DB has no model of this protein." ])
    end

    it "is a 503, not an empty card, when the structure sources cannot be reached" do
      allele = plant(coding)
      allow(BioServiceClient).to receive(:resolve_structure)
        .and_raise(BioServiceClient::Error.new("HTTP 502", status: 502, detail: "Structure sources unavailable"))

      structure_of(allele)

      expect(response).to have_http_status(:service_unavailable)
      expect(body["error"]).to include("retry")
    end

    it "is a 503 when the bioservice itself is down" do
      allele = plant(coding)
      allow(BioServiceClient).to receive(:resolve_structure).and_raise(BioServiceClient::Unavailable, "refused")

      structure_of(allele)

      expect(response).to have_http_status(:service_unavailable)
    end
  end
end
