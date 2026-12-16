require "rails_helper"

RSpec.describe "Reference disease API", type: :request do
  let(:path) { "/api/reference/v1/diseases/MONDO:0009061" }
  let!(:genome) { create(:genome, accession_number: "GCF_000001405.40", species: "Homo sapiens") }
  let!(:disease) do
    ReferenceTerm.create!(ontology: "MONDO", term_id: "MONDO:0009061", name: "cystic fibrosis",
      xrefs: [ "OMIM:219700", "Orphanet:586" ],
      payload: { "property_value" => [ "skos:exactMatch OMIM:219700", "skos:exactMatch Orphanet:586" ] })
  end
  let!(:gene) do
    create(:gene, genome: genome, gene_id: 1080, symbol: "CFTR", chromosome_accession: "NC_000007.14",
      start: 100, stop: 500, orientation: "minus", xrefs: { "HGNC" => "HGNC:1884", "Ensembl" => "ENSG00000001626" },
      uniprot_accession: "P13569", nucleotide_sequence: "PRIVATE_TO_SEQUENCE_ENDPOINT", protein_sequence: "NOT_IN_DISEASE_RESPONSE")
  end

  def evidence(source: "gencc", key: SecureRandom.hex(8), **attributes)
    ReferenceEvidenceRecord.create!({ source: source, record_key: key, gene_id: "HGNC:1884",
      gene_symbol: "CFTR", disease_id: disease.term_id, classification: "Definitive" }.merge(attributes))
  end

  def body = response.parsed_body

  before do
    (ReferenceData::Disease::SOURCES + %w[mondo hpo_terms]).each do |source|
      ReferenceDataRelease.create!(source: source, sha256: "a" * 64, version: "fixture-v1",
        record_count: 0, imported_at: Time.utc(2026, 10, 1))
    end
  end

  it "serves public disease evidence and bounded gene locations without sequences" do
    record = evidence(inheritance: "Autosomal recessive", payload: {
      "submitted_as_pmids" => "12345678, 23456789", "submitter_title" => "ClinGen",
      "submitted_as_submission_id" => "original-assertion", "moi_curie" => "HP:0000007",
      "submitted_as_public_report_url" => "https://example.org/assertion"
    })
    create(:transcript, genome: genome, gene: gene, ncbi_gene_id: "1080",
      chromosome_accession: gene.chromosome_accession, transcript_accession: "NM_000492.4", is_representative: true)
    get path

    expect(response).to have_http_status(:ok)
    expect(body["schema_version"]).to eq("1.0")
    expect(body["partial"]).to be(false)
    expect(body["availability"]["phenotypes"]["state"]).to eq("not_requested")
    item = body.dig("genes", "items", 0)
    expect(item).to include("id" => "HGNC:1884", "ncbi_gene_ids" => [ "1080" ], "uniprot_accessions" => [ "P13569" ])
    locus = item.fetch("loci").first
    expect(locus).to include("start" => 100, "stop" => 500, "strand" => "-", "coordinate_system" => "1-based-inclusive",
      "representative_transcript" => "NM_000492.4", "assembly_accession" => genome.accession_number)
    expect(locus.dig("links", "transcript_structures")).to include("contig=NC_000007.14", "start=100", "stop=500")
    expect(locus.dig("links", "gene_sequence")).to include("transcript=NM_000492.4")
    assertion = body.dig("gene_associations", "items", 0)
    expect(assertion).to include("id" => "gencc:#{record.record_key}", "classification_original" => "Definitive")
    expect(assertion.dig("provenance", "upstream_assertion_id")).to eq("original-assertion")
    expect(assertion.dig("provenance", "references").map { |ref| ref["type"] }).to eq(%w[PMID PMID])
    expect(response.body).not_to include("PRIVATE_TO_SEQUENCE_ENDPOINT", "NOT_IN_DISEASE_RESPONSE", "nucleotide_sequence", "protein_sequence")
  end

  it "joins HPO evidence only through explicit exact mappings and retains negation and frequency" do
    ReferenceTerm.create!(ontology: "HP", term_id: "HP:0000001", name: "Fixture phenotype")
    evidence(source: "hpo_disease_phenotype", disease_id: "ORPHA:586", gene_id: nil, gene_symbol: nil,
      phenotype_id: "HP:0000001", classification: "PCS",
      payload: { "qualifier" => "NOT", "frequency" => "1/2", "reference" => "PMID:12345678;OMIM:219700", "onset" => "HP:0003593" })
    get path, params: { include: "phenotypes" }

    expect(response).to have_http_status(:ok)
    item = body.dig("phenotypes", "items", 0)
    expect(item).to include("label" => "Fixture phenotype", "qualifier" => "NOT", "frequency_original" => "1/2", "evidence_code" => "PCS")
    expect(item["mapping"]).to include("original_disease_id" => "ORPHA:586", "method" => "exact")
    expect(item.dig("provenance", "references").last).to include("type" => "source_reference", "id" => "OMIM:219700")
  end

  it "excludes unqualified cross-references and reports the mapping gap" do
    disease.update!(payload: {})
    evidence(source: "hpo_gene_disease", disease_id: "OMIM:219700", gene_id: "NCBIGene:1080")
    get path
    expect(body.dig("gene_associations", "items")).to be_empty
    expect(body["partial"]).to be(true)
    expect(body["warnings"].map { |warning| warning["code"] }).to include("excluded_disease_mappings")
  end

  it "rejects an exact cross-reference claimed by two active MONDO terms" do
    ReferenceTerm.create!(ontology: "MONDO", term_id: "MONDO:0009999", xrefs: [ "OMIM:219700" ],
      payload: { "property_value" => "skos:exactMatch OMIM:219700" })
    evidence(source: "hpo_gene_disease", disease_id: "OMIM:219700")
    get path
    expect(body.dig("gene_associations", "items")).to be_empty
    expect(body.dig("disease", "mapping_exclusions")).to include(
      "original_disease_id" => "OMIM:219700", "reason" => "ambiguous_exact_match")
  end

  it "accepts explicitly qualified OBO xrefs and does not confuse a longer identifier" do
    disease.update!(payload: { "xref_assertions" => [ 'OMIM:219700 {source="MONDO:equivalentTo"}',
      'Orphanet:586 {source="MONDO:equivalentToOther"}' ] })
    evidence(source: "hpo_gene_disease", disease_id: "OMIM:219700", gene_id: "1080")
    evidence(source: "hpo_gene_disease", disease_id: "ORPHA:586", gene_id: "1080")
    get path
    expect(body.dig("gene_associations", "total")).to eq(1)
    expect(body.dig("gene_associations", "items", 0, "gene_id")).to eq("HGNC:1884")
  end

  it "detects competing exact assertions even when the other term has no flat xrefs" do
    ReferenceTerm.create!(ontology: "MONDO", term_id: "MONDO:0009999",
      payload: { "property_value" => "skos:exactMatch OMIM:219700" })
    evidence(source: "hpo_gene_disease", disease_id: "OMIM:219700")
    get path
    expect(body.dig("gene_associations", "items")).to be_empty
    expect(body.dig("disease", "mapping_exclusions")).to include(
      "original_disease_id" => "OMIM:219700", "reason" => "ambiguous_exact_match")
  end

  it "does not promote a cross-reference with contradictory exact and close mappings" do
    disease.update!(payload: { "property_value" => [ "skos:exactMatch OMIM:219700", "skos:closeMatch OMIM:219700" ] })
    evidence(source: "hpo_gene_disease", disease_id: "OMIM:219700")
    get path
    expect(body.dig("gene_associations", "items")).to be_empty
    expect(body["partial"]).to be(true)
  end

  it "detects competing Orphanet mappings across identifier spellings" do
    ReferenceTerm.create!(ontology: "MONDO", term_id: "MONDO:0009999", xrefs: [ "ORPHA:586" ],
      payload: { "property_value" => "skos:exactMatch ORPHA:586" })
    evidence(source: "hpo_gene_disease", disease_id: "Orphanet:586")
    get path
    expect(body.dig("gene_associations", "items")).to be_empty
    expect(body.dig("disease", "mapping_exclusions")).to include(
      "original_disease_id" => "Orphanet:586", "reason" => "ambiguous_exact_match")
  end

  it "keeps refuted assertions separate and does not treat a shared gene as a shared disease" do
    evidence(classification: "Refuted")
    evidence(source: "clingen_validity", classification: "Limited")
    evidence(disease_id: "MONDO:0009999", classification: "Definitive")
    get path
    expect(body.dig("gene_associations", "items").map { |item| item["classification_original"] }).to contain_exactly("Refuted", "Limited")
    expect(body.dig("genes", "total")).to eq(1)
  end

  it "keeps multiple loci separate and excludes the same gene on another assembly" do
    evidence
    create(:gene, genome: genome, gene_id: 1080, symbol: "CFTR", chromosome_accession: "NC_OTHER.1",
      start: 800, stop: 900, xrefs: { "HGNC" => "HGNC:1884" })
    create(:gene, gene_id: 1080, symbol: "CFTR", chromosome_accession: "NC_FOREIGN.1", xrefs: { "HGNC" => "HGNC:1884" })
    get path
    expect(body.dig("genes", "items", 0, "loci").map { |locus| locus["chromosome_accession"] })
      .to contain_exactly("NC_000007.14", "NC_OTHER.1")
    expect(response.body).not_to include("NC_FOREIGN.1")
  end

  it "retains associated genes without known genomic locations" do
    evidence(gene_id: "HGNC:9999", gene_symbol: "UNMAPPED")
    get path
    expect(body.dig("genes", "items", 0)).to include("id" => "HGNC:9999", "loci" => [])
    expect(body["warnings"]).to include("code" => "location_unavailable", "gene_id" => "HGNC:9999")
  end

  it "does not resolve gene identity from a shared symbol alone" do
    evidence(gene_id: "HGNC:9999", gene_symbol: "CFTR")
    get path
    expect(body.dig("genes", "items", 0)).to include("id" => "HGNC:9999", "loci" => [], "uniprot_accessions" => [])
  end

  it "flags missing phenotype labels without discarding the annotation" do
    evidence(source: "hpo_disease_phenotype", disease_id: "OMIM:219700", gene_id: nil,
      phenotype_id: "HP:9999999", payload: { "qualifier" => "NOT" })
    get path, params: { include: "phenotypes" }
    expect(body.dig("phenotypes", "items", 0)).to include("hpo_id" => "HP:9999999", "label" => nil, "qualifier" => "NOT")
    expect(body["partial"]).to be(true)
    expect(body["warnings"]).to include("code" => "phenotype_label_unavailable", "hpo_ids" => [ "HP:9999999" ])
  end

  it "flags unsupported gene identifiers without using a symbol-only fallback" do
    evidence(gene_id: "Unknown:1080")
    get path
    expect(body.dig("gene_associations", "items", 0, "gene_id")).to be_nil
    expect(body.dig("genes", "items")).to be_empty
    expect(body["partial"]).to be(true)
    expect(body["warnings"]).to include("code" => "gene_identity_unavailable", "count" => 1)
  end

  it "returns G2P mechanisms and labels dosage as gene-level context" do
    evidence(source: "g2p", payload: { "molecular mechanism" => "loss of function", "molecular mechanism support" => "inferred",
      "allelic requirement" => "biallelic_autosomal", "publications" => "12345678" })
    evidence(source: "clingen_dosage", disease_id: nil, payload: { "HAPLOINSUFFICIENCY" => "Sufficient evidence" })
    get path, params: { include: "mechanisms" }
    items = body.dig("mechanisms", "items")
    expect(items.find { |item| item["scope"] == "gene" }).to include("disease_id" => nil,
      "context_for_disease_id" => disease.term_id, "haploinsufficiency" => "Sufficient evidence")
    expect(items.find { |item| item["scope"] == "disease_gene" }).to include("molecular_mechanism" => "loss of function", "mechanism_support" => "inferred")
  end

  it "paginates independently without repeating assertions" do
    3.times { |i| evidence(key: "record-#{i}") }
    get path, params: { page_size: 1, include: "gene_associations" }
    ids = []
    loop do
      expect(response).to have_http_status(:ok)
      ids.concat(body.dig("gene_associations", "items").map { |item| item["id"] })
      next_link = body.dig("gene_associations", "next")
      break unless next_link
      get next_link
    end
    expect(ids).to eq(%w[gencc:record-0 gencc:record-1 gencc:record-2])
  end

  it "rejects tampered cursors and cursors reused for a different disease or collection" do
    2.times { evidence }
    get path, params: { page_size: 1 }
    next_link = body.dig("gene_associations", "next")
    get "#{next_link}invalid"
    expect(response).to have_http_status(:bad_request)
    get next_link.sub("MONDO:0009061", "MONDO:0009062")
    expect(response).to have_http_status(:bad_request)
    get next_link.sub("/gene_associations?", "/phenotypes?")
    expect(response).to have_http_status(:bad_request)
  end

  it "rejects a continuation when evidence changes even without updating updated_at" do
    record = evidence
    evidence
    get path, params: { page_size: 1 }
    next_link = body.dig("gene_associations", "next")
    record.update_columns(classification: "Refuted")
    get next_link
    expect(response).to have_http_status(:conflict)
    expect(body.dig("error", "code")).to eq("snapshot_expired")
  end

  it "rejects a continuation when a gene's coordinates change" do
    2.times { evidence }
    get path, params: { page_size: 1 }
    next_link = body.dig("gene_associations", "next")
    gene.update_columns(stop: 600)
    get next_link
    expect(response).to have_http_status(:conflict)
  end

  it "does not expire a continuation for an unrelated disease's evidence" do
    2.times { evidence }
    get path, params: { page_size: 1 }
    next_link = body.dig("gene_associations", "next")
    evidence(disease_id: "MONDO:0009999")
    get next_link
    expect(response).to have_http_status(:ok)
  end

  it "distinguishes an empty loaded source from an unavailable source" do
    get path, params: { include: "phenotypes" }
    expect(body.dig("availability", "phenotypes", "state")).to eq("empty")
    expect(body.dig("phenotypes", "total")).to eq(0)
    ReferenceDataRelease.find_by!(source: "hpo_disease_phenotype").destroy!
    get path, params: { include: "phenotypes" }
    expect(body.dig("availability", "phenotypes", "state")).to eq("unavailable")
    expect(body.dig("phenotypes", "total")).to be_nil
    expect(body["partial"]).to be(true)
  end

  it "serves legacy imports with unknown source versions rather than inspecting current files" do
    evidence
    ReferenceDataRelease.delete_all
    get path
    expect(response).to have_http_status(:ok)
    expect(body.dig("gene_associations", "items", 0, "provenance", "source_version")).to be_nil
    expect(body["source_versions"].find { |source| source["source"] == "gencc" })
      .to include("metadata_status" => "unknown", "version" => nil)
  end

  it "returns an obsolete term without importing its replacement's evidence" do
    disease.update!(payload: { "is_obsolete" => "true", "replaced_by" => "MONDO:0009999" })
    evidence(disease_id: "MONDO:0009999")
    evidence(disease_id: "OMIM:219700", source: "hpo_gene_disease")
    get path
    expect(body["disease"]).to include("is_obsolete" => true, "replaced_by" => [ "MONDO:0009999" ])
    expect(body.dig("gene_associations", "items")).to be_empty
  end

  [ 0, -1, 501, "NaN", "1.5", [ 1 ] ].each do |value|
    it "rejects invalid page_size #{value.inspect}" do
      get path, params: { page_size: value }
      expect(response).to have_http_status(:bad_request)
    end
  end

  [ "", "genes,", "genes,patients", [ "genes" ] ].each do |value|
    it "rejects invalid include #{value.inspect}" do
      get path, params: { include: value }
      expect(response).to have_http_status(:bad_request)
    end
  end

  it "reports invalid IDs, unknown IDs, and unavailable assemblies explicitly" do
    get "/api/reference/v1/diseases/MONDO:123"
    expect(response).to have_http_status(:bad_request)
    get "/api/reference/v1/diseases/MONDO:9999999"
    expect(response).to have_http_status(:not_found)
    get path, params: { assembly: "GRCh37" }
    expect(response).to have_http_status(:unprocessable_entity)
    genome.update!(status: "building")
    get path
    expect(response).to have_http_status(:unprocessable_entity)
  end

  it "returns a service error rather than an empty success when MONDO is missing" do
    disease.destroy!
    get path
    expect(response).to have_http_status(:service_unavailable)
    expect(body.dig("error", "code")).to eq("reference_data_unavailable")
  end

  it "returns a generic service error without database details on a failed read" do
    allow(ReferenceDataRelease).to receive(:where).and_raise(ActiveRecord::StatementInvalid, "secret filesystem path")
    get path
    expect(response).to have_http_status(:service_unavailable)
    expect(response.body).not_to include("secret filesystem path")
  end

  it "never reads patient, job or analysis tables" do
    evidence
    reads = []
    subscriber = ->(_name, _start, _finish, _id, data) { reads << data[:sql] }
    ActiveSupport::Notifications.subscribed(subscriber, "sql.active_record") { get path, params: { include: ReferenceData::Disease::COLLECTIONS.join(",") } }
    expect(response).to have_http_status(:ok)
    expect(reads.join(" ")).not_to match(/FROM\s+"?(?:jobs|users|samples|variant_calls|analysis_runs|allele_annotations)"?\b/i)
  end
end
