require "rails_helper"

# The evidence panel's sequence view over the wire, on the deletion it was
# designed from: FRYL c.3564_3565del, chr4:48563978 AAG>A on GRCh38, a minus-
# strand gene, so the bases come back reverse-complemented and match
# MutationTaster's snippet exactly.
RSpec.describe "Variant sequences", type: :request do
  let(:job) { Job.create!(job_type: :vcf_file, status: :completed, claim_digest: claim_as!) }
  let(:run) do
    AnalysisRun.create!(job: job, assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
                        annotation_provider: AnalysisRun::PROVIDER_NATIVE, study_design: AnalysisRun::TRIO)
  end
  let(:chromosome) { "NC_000004.12" }
  # GRCh38 chr4:48563959-48564000, the genome's own strand.
  let(:genome) { "AACATTAGCAATGGCTTTAAAGCAGCCGGCCGCCACCCTCCC" }
  let(:genome_start) { 48_563_959 }
  # A stand-in for NP_055845.1: 3,013 residues with FRYL's Cys1188 and Phe1189.
  let(:protein) { "M#{'A' * 1186}CF#{'K' * 1824}" }
  let!(:gene) do
    create(:gene, symbol: "FRYL", chromosome_accession: chromosome, protein_sequence: protein,
                  transcript_accession: "NM_015030.2", protein_accession: "NP_055845.1", uniprot_accession: "O94915")
  end
  let(:fryl) do
    { "gene_symbol" => "FRYL", "vep_symbol" => "FRYL", "vep_consequence" => "frameshift_variant",
      "vep_transcript" => "ENST00000358350", "vep_mane_select" => "NM_015030.2",
      "vep_hgvsc" => "ENST00000358350.9:c.3564_3565del", "vep_hgvsp" => "ENSP00000351113.4:p.Phe1189Ter",
      "vep_strand" => -1, "vep_cds_position" => "3564-3565", "vep_protein_position" => "1188-1189",
      "vep_amino_acids" => "CF/CX", "vep_codons" => "tgCTtt/tgtt", "vep_domains" => [ "Pfam:PF14228" ],
      "vep_protein_length_change" => -1825, "vep_downstream_protein" => "", "vep_nmd_escape" => false }
  end

  before do
    allow(ReadReference).to receive(:bases) do |build:, contig:, start:, stop:|
      expect([ build, contig ]).to eq([ "GRCh38", chromosome ])
      genome[(start - genome_start)..(stop - genome_start)]
    end
  end

  def plant(payload, in_run: run, ref: "AAG", alt: "A", pos: 48_563_978)
    allele = Allele.create!(assembly_accession: in_run.assembly_accession, chromosome_accession: chromosome,
      chrom_label: "chr4", pos: pos, end_pos: pos + ref.length - 1, ref: ref, alt: alt, variant_class: Allele::SNV,
      allele_hash: Allele.canonical_hash(assembly_accession: in_run.assembly_accession,
                                         chromosome_accession: chromosome, pos: pos, ref: ref, alt: alt))
    RunVariant.create!(analysis_run: in_run, allele: allele, first_pass_ordinal: 1,
                       first_pass_template: FilterTemplates::DEFAULT)
    AlleleAnnotation.create!(allele: allele, analysis_run: in_run, source_key: AlleleAnnotation::NATIVE_SOURCE,
                             payload: payload)
    allele
  end

  def sequence_of(allele, in_run: run) = get("/api/analysis_runs/#{in_run.id}/variants/#{allele.id}/sequence")
  def body = JSON.parse(response.body)

  it "draws the bases in the gene's direction, as MutationTaster does" do
    sequence_of(plant(fryl))

    expect(response).to have_http_status(:ok)
    dna = body["dna"]
    expect(dna).to include("status" => "shown", "orientation" => "gene", "strand" => "-",
                           "ref" => "CT", "alt" => "", "start" => 48_563_979, "stop" => 48_563_980)
    expect("#{dna['before']}#{dna['ref']}#{dna['after']}").to eq("GGGAGGGTGGCGGCCGGCTGCTTTAAAGCCATTGCTAATGTT")
    expect(body["variant"]).to include("hgvsc" => "ENST00000358350.9:c.3564_3565del", "codons" => "tgCTtt/tgtt")
  end

  it "cuts the stored protein where VEP says, and checks the cut against Downstream's length change" do
    sequence_of(plant(fryl))

    protein_json = body["protein"]
    expect(protein_json).to include("status" => "shown", "accession" => "NP_055845.1", "ref_length" => 3013,
                                    "alt_length" => 1188, "truncating" => true, "nmd_escape" => false,
                                    "ref_changed" => [ 1189, 3013 ], "alt_changed" => [ 1189, 1189 ],
                                    "domains" => [ "Pfam:PF14228" ])
    expect(protein_json["altered"]).to eq("#{protein[0, 1188]}*")
  end

  it "lists the UniProt features the cut reaches: across it, after it, not before it" do
    ProteinFeature.create!(gene_symbol: "FRYL", uniprot_accession: "O94915", feature_type: ProteinFeature::DOMAIN, name: "Early",
                           start_pos: 10, end_pos: 50, protein_length: 3013)
    ProteinFeature.create!(gene_symbol: "FRYL", uniprot_accession: "O94915", feature_type: ProteinFeature::DOMAIN, name: "Across",
                           start_pos: 1100, end_pos: 1300, protein_length: 3013)
    ProteinFeature.create!(gene_symbol: "FRYL", uniprot_accession: "O94915", feature_type: ProteinFeature::MOTIF, name: "Late",
                           start_pos: 2000, end_pos: 2100, protein_length: 3013)

    sequence_of(plant(fryl))

    items = body["features"]["items"]
    expect(items.map { |f| [ f["name"], f["effect"] ] }).to eq([ [ "Across", "cut" ], [ "Late", "lost" ] ])
    expect(body["features"]["numbering_note"]).to be_nil
  end

  it "reads the genome strand, and says so, for a run annotated before VEP's strand was kept" do
    old = fryl.except("vep_strand", "vep_cds_position", "vep_protein_position", "vep_amino_acids", "vep_codons",
                      "vep_domains", "vep_protein_length_change", "vep_downstream_protein", "vep_nmd_escape")

    sequence_of(plant(old))

    expect(body["dna"]).to include("orientation" => "genome", "strand" => "+", "ref" => "AG", "alt" => "")
    expect(body["protein"]).to include("status" => "not_annotated")
    expect(body["protein"]["reason"]).to include("re-annotating the run adds them")
    expect(body["features"]).to be_nil
  end

  # An upload sends only alleles under 1% in gnomAD to VEP, so a common coding
  # allele has ANNOVAR's consequence and no VEP field at all. Re-annotating
  # would not change that, and the card must not say it would.
  it "does not offer re-annotation for a common allele VEP was never asked about" do
    common = { "gene_symbol" => "FRYL", "effect" => "frameshift deletion",
               "gnomad_exome_all" => 0.004, "gnomad_genome_all" => 0.23 }

    sequence_of(plant(common))

    expect(body["dna"]).to include("status" => "shown", "orientation" => "genome")
    expect(body["protein"]).to include("status" => "not_annotated")
    expect(body["protein"]["reason"]).to include("under 1% in gnomAD")
    expect(body["protein"]["reason"]).not_to include("re-annotating")
  end

  it "says VEP did not place a rare coding allele it was asked about" do
    rare = { "gene_symbol" => "FRYL", "effect" => "frameshift deletion", "gnomad_genome_all" => 0.0001 }

    sequence_of(plant(rare))

    expect(body["protein"]["reason"]).to include("VEP did not place this allele")
    expect(body["protein"]["reason"]).not_to include("re-annotating")
  end

  it "does not draw a protein VEP did not describe" do
    sequence_of(plant(fryl.merge("vep_transcript" => "ENST00000999999", "vep_mane_select" => nil)))

    expect(body["protein"]["status"]).to eq("no_protein")
    expect(body["protein"]["reason"]).to include("NP_055845.1")
  end

  it "does not draw a frameshift whose new frame was not translated" do
    sequence_of(plant(fryl.except("vep_protein_length_change", "vep_downstream_protein")))

    expect(body["protein"]).to include("status" => "not_built")
    expect(body["protein"]["reason"]).to include("Downstream")
  end

  it "refuses residues the stored protein does not have" do
    sequence_of(plant(fryl.merge("vep_amino_acids" => "WF/WX")))

    expect(body["protein"]["status"]).to eq("mismatch")
  end

  it "says the bases disagree rather than drawing a reference the allele does not name" do
    sequence_of(plant(fryl, ref: "ATT", alt: "A"))

    expect(body["dna"]["status"]).to eq("mismatch")
  end

  it "has no bases to draw for a symbolic allele" do
    sequence_of(plant(fryl, ref: "A", alt: "<DEL>"))

    expect(body["dna"]["status"]).to eq("not_shown")
  end

  it "is refused for a run that is not the reader's, as if it did not exist" do
    stranger = AnalysisRun.create!(job: Job.create!(job_type: :vcf_file, status: :completed),
                                   assembly_accession: run.assembly_accession,
                                   annotation_provider: AnalysisRun::PROVIDER_NATIVE, study_design: AnalysisRun::TRIO)
    allele = plant(fryl, in_run: stranger)

    sequence_of(allele, in_run: stranger)

    expect(response).to have_http_status(:not_found)
  end

  it "is a 404 for an allele not in the run" do
    other = AnalysisRun.create!(job: job, assembly_accession: run.assembly_accession,
                                annotation_provider: AnalysisRun::PROVIDER_NATIVE, study_design: AnalysisRun::TRIO)
    allele = plant(fryl, in_run: other)

    sequence_of(allele)

    expect(response).to have_http_status(:not_found)
  end
end
