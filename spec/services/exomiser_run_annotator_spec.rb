require "rails_helper"
require "tmpdir"

# The stage that asks Exomiser to rank a run's whole file against the patient's
# phenotype, writes its answer onto each allele, and adds its top genes'
# variants to the candidate list. Exomiser itself is stubbed at the bioservice
# call; the tables it "returns" have the columns of a real Exomiser 15.1.0 run
# (docs/VARIANT_PIPELINE.md, "Phenotype ranking with Exomiser").
RSpec.describe ExomiserRunAnnotator do
  around do |example|
    Dir.mktmpdir do |root|
      @root = root
      example.run
    end
  end

  let(:job) { Job.create!(job_type: :vcf_file, status: :running) }
  let(:run) do
    AnalysisRun.create!(job: job, assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
                        annotation_provider: AnalysisRun::PROVIDER_NATIVE, study_design: AnalysisRun::TRIO,
                        phenotype_terms: %w[HP:0001250 hp:0001263])
  end

  VARIANT_COLUMNS = %w[
    #RANK ID GENE_SYMBOL ENTREZ_GENE_ID MOI P-VALUE EXOMISER_GENE_COMBINED_SCORE EXOMISER_GENE_PHENO_SCORE
    EXOMISER_GENE_VARIANT_SCORE EXOMISER_VARIANT_SCORE CONTRIBUTING_VARIANT WHITELIST_VARIANT VCF_ID RS_ID CONTIG
    START END REF ALT CHANGE_LENGTH QUAL FILTER GENOTYPE FUNCTIONAL_CLASS HGVS EXOMISER_ACMG_CLASSIFICATION
    EXOMISER_ACMG_EVIDENCE EXOMISER_ACMG_DISEASE_ID EXOMISER_ACMG_DISEASE_NAME
  ].freeze
  GENE_COLUMNS = %w[#RANK ID GENE_SYMBOL ENTREZ_GENE_ID MOI P-VALUE EXOMISER_GENE_COMBINED_SCORE HUMAN_PHENO_EVIDENCE].freeze

  # An allele of this run, surfaced by the cascade or not. A symbolic one is
  # placed by its END, as the ingester places it.
  def plant(pos, ref: "C", alt: "T", end_pos: nil, surfaced: true)
    end_pos ||= pos + [ ref.length, alt.length ].max - 1
    hash = Allele.canonical_hash(assembly_accession: run.assembly_accession, chromosome_accession: "NC_000020.11",
                                 pos: pos, ref: ref, alt: alt, end_pos: end_pos)
    allele = Allele.create!(assembly_accession: run.assembly_accession, chromosome_accession: "NC_000020.11",
                            chrom_label: "chr20", pos: pos, end_pos: end_pos, ref: ref, alt: alt, allele_hash: hash,
                            variant_class: alt.start_with?("<") ? Allele::CNV : Allele::SNV)
    RunVariant.create!(analysis_run: run, allele: allele, first_pass_ordinal: surfaced ? 1 : nil,
                       first_pass_template: surfaced ? FilterTemplates::DEFAULT : nil)
    allele
  end

  # The ID tools/exomiser.py writes into the VCF and Exomiser hands back.
  def vcf_id(allele)
    stop = allele.alt.start_with?("<") ? allele.end_pos : "."
    [ "chr20", allele.pos, allele.ref, allele.alt, stop ].join("|")
  end

  def variant_row(allele, rank:, gene:, moi:, score:, contributing: 1, **extra)
    values = { "#RANK" => rank, "ID" => "20-#{allele.pos}-#{allele.ref}-#{allele.alt}_#{moi}", "GENE_SYMBOL" => gene,
               "MOI" => moi, "P-VALUE" => "0.0002", "EXOMISER_GENE_COMBINED_SCORE" => score,
               "EXOMISER_GENE_PHENO_SCORE" => "0.8740", "EXOMISER_GENE_VARIANT_SCORE" => "1.0000",
               "EXOMISER_VARIANT_SCORE" => "1.0000", "CONTRIBUTING_VARIANT" => contributing,
               "VCF_ID" => vcf_id(allele), "FILTER" => "PASS",
               "EXOMISER_ACMG_CLASSIFICATION" => "NOT_AVAILABLE" }.merge(extra.transform_keys(&:to_s))
    VARIANT_COLUMNS.map { |column| values[column] }.join("\t")
  end

  def tables(variant_rows, gene_rows = [])
    work = File.join(@root, "uploads", job.job_id, "exomiser")
    FileUtils.mkdir_p(work)
    File.write(File.join(work, "exomiser.variants.tsv"), ([ VARIANT_COLUMNS.join("\t") ] + variant_rows).join("\n") + "\n")
    File.write(File.join(work, "exomiser.genes.tsv"),
               ([ GENE_COLUMNS.join("\t") ] + gene_rows.map { |row| row.join("\t") }).join("\n") + "\n")
    { "success" => true, "variants_path" => File.join(work, "exomiser.variants.tsv"),
      "genes_path" => File.join(work, "exomiser.genes.tsv"), "report_path" => File.join(work, "exomiser.html"),
      "receipt" => { "tool" => "Exomiser", "version" => "15.1.0", "hg38_data" => "2602", "phenotype_data" => "2602" } }
  end

  def payload_for(allele)
    AlleleAnnotation.find_by(allele_id: allele.id, analysis_run_id: run.id,
                             source_key: AlleleAnnotation::NATIVE_SOURCE)&.payload
  end

  def stamp_of(allele) = RunVariant.find_by!(analysis_run: run, allele: allele).slice(:first_pass_ordinal, :first_pass_template)

  before do
    merged = File.join(@root, "uploads", job.job_id, "merge", "merged.vcf.gz")
    FileUtils.mkdir_p(File.dirname(merged))
    File.write(merged, "")
    File.write("#{merged}.tbi", "")
    job.update!(genome_file_path: merged)
    run.analysis_passes.create!(
      filter_set: FilterSet.create!(name: "t", version: 1, definition: { "all" => [] }),
      ordinal: 1, variant_count: 2, new_variant_count: 2
    )
    run.samples.create!(name: "kid", ordinal: 0, pedigree_role: Sample::PROBAND, sex: "male", family_id: "F7")
    run.samples.create!(name: "mum", ordinal: 1, pedigree_role: Sample::MOTHER, affected: false)
    run.samples.create!(name: "dad", ordinal: 2, pedigree_role: Sample::FATHER)
  end

  it "hands Exomiser the whole file, the family and the phenotype, and writes its ranking onto each allele" do
    causal = plant(63_413_555)
    other = plant(1_000)
    answer = tables(
      [ variant_row(causal, rank: 1, gene: "KCNQ2", moi: "AD", score: "0.9912",
                    EXOMISER_ACMG_CLASSIFICATION: "LIKELY_PATHOGENIC", EXOMISER_ACMG_EVIDENCE: "PS2,PM2_Supporting,PP5_Strong",
                    EXOMISER_ACMG_DISEASE_ID: "OMIM:613720", EXOMISER_ACMG_DISEASE_NAME: "Developmental and epileptic encephalopathy 7"),
        variant_row(other, rank: 212, gene: "DEFB125", moi: "AD", score: "0.0031", contributing: 0) ],
      [ [ 1, "KCNQ2_AD", "KCNQ2", 3785, "AD", "0.0002", "0.9912",
          "Developmental and epileptic encephalopathy 7 (OMIM:613720): Seizure (HP:0001250)-Seizure (HP:0001250), " ] ]
    )
    expect(BioServiceClient).to receive(:exomiser) do |**request|
      expect(request).to include(vcf_path: job.genome_file_path, proband: "kid", sex: "male",
                                 hpo_terms: %w[HP:0001250 HP:0001263])
      expect(request[:work_dir]).to end_with("uploads/#{job.job_id}/exomiser")
      expect(request[:pedigree]).to eq([
        { name: "kid", family: "F7", father: "dad", mother: "mum", sex: "male", affected: true },
        { name: "mum", family: "F7", sex: "female", affected: false },
        { name: "dad", family: "F7", sex: "male" }   # nobody said whether he is affected
      ])
      answer
    end

    receipt = described_class.new(run).annotate!

    expect(payload_for(causal)).to include(
      "exomiser_rank" => 1, "exomiser_gene" => "KCNQ2", "exomiser_moi" => "AD", "exomiser_score" => 0.9912,
      "exomiser_phenotype_score" => 0.874, "exomiser_contributing" => true,
      "exomiser_disease" => { "id" => "OMIM:613720", "name" => "Developmental and epileptic encephalopathy 7" },
      "exomiser_acmg_classification" => "LIKELY_PATHOGENIC",
      "exomiser_acmg_evidence" => %w[PS2 PM2_Supporting PP5_Strong],
      "exomiser_phenotype_evidence" => "Developmental and epileptic encephalopathy 7 (OMIM:613720): Seizure (HP:0001250)-Seizure (HP:0001250)"
    )
    expect(payload_for(other)).to include("exomiser_rank" => 212, "exomiser_contributing" => false)
    expect(payload_for(other)).not_to have_key("exomiser_acmg_classification")
    expect(receipt).to include("alleles_processed" => 2, "alleles_matched" => 2, "match_method" => "vcf_id",
                               "variants_ranked" => 2, "surfaced" => 0)
    expect(receipt["exomiser"]).to include("version" => "15.1.0", "hg38_data" => "2602")
    expect(run.reload.available_fields).to include("exomiser_rank")
  end

  # The point of ranking the whole file: a cause the cascade missed still reaches
  # the list, labelled as Exomiser's find, with what a pass surfaced left as it is.
  it "adds the contributing variants of its top genes that no pass surfaced, and only those" do
    missed = plant(5_000, surfaced: false)
    passenger = plant(5_100, surfaced: false)
    low = plant(5_200, surfaced: false)
    claimed = plant(5_300)
    allow(BioServiceClient).to receive(:exomiser).and_return(tables([
      variant_row(missed, rank: 2, gene: "SCN1A", moi: "AD", score: "0.95"),
      variant_row(passenger, rank: 2, gene: "SCN1A", moi: "AD", score: "0.95", contributing: 0),
      variant_row(low, rank: described_class::TOP_GENES + 1, gene: "TTN", moi: "AR", score: "0.10"),
      variant_row(claimed, rank: 1, gene: "KCNQ2", moi: "AD", score: "0.99")
    ]))

    receipt = described_class.new(run).annotate!

    expect(stamp_of(missed)).to eq("first_pass_ordinal" => 1, "first_pass_template" => "exomiser")
    expect(stamp_of(passenger)).to eq("first_pass_ordinal" => nil, "first_pass_template" => nil)
    expect(stamp_of(low)).to eq("first_pass_ordinal" => nil, "first_pass_template" => nil)
    expect(stamp_of(claimed)).to eq("first_pass_ordinal" => 1, "first_pass_template" => FilterTemplates::DEFAULT)
    expect(receipt["surfaced"]).to eq(1)
    # Ranked variants carry their rank whether or not they are in the list, so a
    # benchmark reads Exomiser's rank over the whole file.
    expect(payload_for(low)).to include("exomiser_rank" => described_class::TOP_GENES + 1)
  end

  it "replaces its own earlier additions when it runs again" do
    earlier = plant(5_000, surfaced: false)
    RunVariant.where(allele: earlier).update_all(first_pass_ordinal: 1, first_pass_template: "exomiser")
    allow(BioServiceClient).to receive(:exomiser).and_return(tables([]))

    described_class.new(run).annotate!

    expect(stamp_of(earlier)).to eq("first_pass_ordinal" => nil, "first_pass_template" => nil)
  end

  it "finds a symbolic allele by its END, and leaves a variant of another run alone" do
    long = plant(9_000, ref: "N", alt: "<DEL>", end_pos: 13_000)
    short = plant(9_000, ref: "N", alt: "<DEL>", end_pos: 9_400)
    elsewhere = AnalysisRun.create!(job: Job.create!(job_type: :vcf_file, status: :completed),
                                    assembly_accession: run.assembly_accession,
                                    annotation_provider: AnalysisRun::PROVIDER_NATIVE, study_design: AnalysisRun::TRIO)
    stranger = Allele.create!(assembly_accession: run.assembly_accession, chromosome_accession: "NC_000020.11",
                              chrom_label: "chr20", pos: 7_000, end_pos: 7_000, ref: "A", alt: "G", variant_class: Allele::SNV,
                              allele_hash: Allele.canonical_hash(assembly_accession: run.assembly_accession,
                                                                 chromosome_accession: "NC_000020.11", pos: 7_000,
                                                                 ref: "A", alt: "G"))
    RunVariant.create!(analysis_run: elsewhere, allele: stranger)

    read = described_class.new(run).read_tables(*tables([
      variant_row(long, rank: 3, gene: "GENE", moi: "AD", score: "0.5"),
      variant_row(stranger, rank: 4, gene: "OTHER", moi: "AD", score: "0.4")
    ]).values_at("variants_path", "genes_path"))

    expect(read.keys).to eq([ long.id ])
    expect(read).not_to have_key(short.id)
  end

  # A variant is listed once per gene and mode of inheritance it was scored under.
  it "keeps a variant's best-ranked row, and among equals the one that counted" do
    allele = plant(2_000)
    allow(BioServiceClient).to receive(:exomiser).and_return(tables([
      variant_row(allele, rank: 9, gene: "GENE", moi: "AR", score: "0.4000"),
      variant_row(allele, rank: 3, gene: "GENE", moi: "AD", score: "0.7000", contributing: 0),
      variant_row(allele, rank: 3, gene: "GENE", moi: "XD", score: "0.7000", contributing: 1)
    ]))

    described_class.new(run).annotate!

    expect(payload_for(allele)).to include("exomiser_rank" => 3, "exomiser_moi" => "XD", "exomiser_contributing" => true)
  end

  # Present-and-null: a candidate Exomiser did not rank is a different fact from
  # a run Exomiser never saw.
  it "writes a null rank for a candidate Exomiser did not rank, and nothing for an unranked non-candidate" do
    ranked = plant(2_000)
    candidate = plant(3_000)
    background = plant(4_000, surfaced: false)
    allow(BioServiceClient).to receive(:exomiser)
      .and_return(tables([ variant_row(ranked, rank: 1, gene: "GENE", moi: "AD", score: "0.9") ]))

    receipt = described_class.new(run).annotate!

    expect(payload_for(candidate)).to eq("exomiser_rank" => nil)
    expect(payload_for(background)).to be_nil
    expect(receipt).to include("alleles_processed" => 2, "alleles_matched" => 1)
  end

  it "replaces the previous ranking rather than adding to it" do
    allele = plant(2_000)
    AlleleAnnotationWriter.new(run).merge!(allele.id => { "exomiser_rank" => 1, "exomiser_disease" => { "id" => "OMIM:1" },
                                                          "gene_symbol" => "GENE" })
    allow(BioServiceClient).to receive(:exomiser)
      .and_return(tables([ variant_row(allele, rank: 40, gene: "GENE", moi: "AD", score: "0.1") ]))

    described_class.new(run).annotate!

    expect(payload_for(allele)).to include("exomiser_rank" => 40, "gene_symbol" => "GENE")
    expect(payload_for(allele)).not_to have_key("exomiser_disease")
  end

  describe "what it cannot run on is a skip that says why" do
    it "refuses a run with no phenotype before anything is written" do
      run.update!(phenotype_terms: [])
      expect(BioServiceClient).not_to receive(:exomiser)

      expect { described_class.new(run).annotate! }
        .to raise_error(RunAnnotator::PreflightError, /no phenotype terms.*variants:phenotype RUN=#{run.id}/m)
    end

    it "keeps the ranking a run has when the host has no Exomiser today" do
      allele = plant(2_000)
      AlleleAnnotationWriter.new(run).merge!(allele.id => { "exomiser_rank" => 5 })
      allow(BioServiceClient).to receive(:exomiser).and_return(
        "success" => false, "unavailable" => true, "error" => "Exomiser is not set up on the bioservice host: missing Java 21"
      )

      expect { described_class.new(run).annotate! }.to raise_error(RunAnnotator::PreflightError, /missing Java 21/)
      expect(payload_for(allele)).to include("exomiser_rank" => 5)
    end

    it "names a family with no proband" do
      run.samples.update_all(pedigree_role: nil)

      expect { described_class.new(run).annotate! }.to raise_error(RunAnnotator::PreflightError, /no proband among its 3 samples/)
    end

    it "says so when the file the run was ingested from is gone" do
      FileUtils.rm_f(job.genome_file_path)

      expect { described_class.new(run).annotate! }.to raise_error(RunAnnotator::PreflightError, /no longer on disk/)
    end

    it "is a skip when the bioservice cannot be reached" do
      allow(BioServiceClient).to receive(:exomiser).and_raise(BioServiceClient::Unavailable.new("connection refused"))

      expect { described_class.new(run).annotate! }.to raise_error(RunAnnotator::PreflightError, /could not be reached/)
    end
  end

  it "sends one person without a pedigree" do
    run.samples.where.not(pedigree_role: Sample::PROBAND).destroy_all
    allele = plant(2_000)
    expect(BioServiceClient).to receive(:exomiser) do |**request|
      expect(request[:pedigree]).to eq([])
      tables([ variant_row(allele, rank: 1, gene: "GENE", moi: "AD", score: "0.9") ])
    end

    described_class.new(run).annotate!
  end

  # The tables of a real run: Exomiser 15.1.0 with data 2602 over the whole of the
  # 1000 Genomes NA12878 trio's chr20 (DRAGEN), with ClinVar 21767 (KCNQ2
  # c.1658G>A) added as a de novo call and five seizure-disorder HPO terms. In
  # PASS_ONLY mode that variant was the only one it ranked.
  it "reads a real Exomiser 15.1.0 table" do
    causal = plant(63_413_555)
    fixtures = Rails.root.join("spec/fixtures/variants/exomiser")

    read = described_class.new(run).read_tables(fixtures.join("exomiser.variants.tsv").to_s,
                                                fixtures.join("exomiser.genes.tsv").to_s)

    expect(read.keys).to eq([ causal.id ])
    expect(read[causal.id]).to include(
      "exomiser_rank" => 1, "exomiser_gene" => "KCNQ2", "exomiser_moi" => "AD", "exomiser_score" => 0.9889,
      "exomiser_phenotype_score" => 0.9746, "exomiser_variant_score" => 1.0, "exomiser_contributing" => true,
      "exomiser_acmg_classification" => "PATHOGENIC",
      "exomiser_disease" => { "id" => "ORPHA:439218", "name" => "KCNQ2-related developmental and epileptic encephalopathy" }
    )
    expect(read[causal.id]["exomiser_acmg_evidence"]).to include("PS2", "PP4_Moderate")
    expect(read[causal.id]["exomiser_phenotype_evidence"])
      .to start_with("KCNQ2-related developmental and epileptic encephalopathy (ORPHA:439218): Seizure (HP:0001250)-Seizure (HP:0001250)")
  end

  # Its additions need ClinVar, gene evidence and ACMG like any candidate, and
  # their annotation rows filled from the cache before those stages read them.
  it "runs first among the local stages, before the candidates' rows are filled from the base" do
    order = []
    LocalRunAnnotation::STAGES.each_value do |klass|
      allow(klass).to receive(:new) do
        double(klass.name).tap do |stage|
          allow(stage).to receive(:annotate!) { order << klass.name; { "alleles_matched" => 0, "alleles_processed" => 0 } }
        end
      end
    end
    allow(RunPayloads).to receive(:base_snapshot).and_return("snapshot")
    allow(RunPayloads).to receive(:materialize!) { order << "materialize"; 0 }

    LocalRunAnnotation.new(run).run!

    expect(order.first(5)).to eq([ "ExomiserRunAnnotator", "StructuralRunAnnotator", "materialize", "HomozygosityRunAnnotator", "RelatednessRunAnnotator" ])
    expect(order.last).to eq("AcmgEvidenceRunAnnotator")
  end

  it "reads its own IDs and nothing else" do
    expect(described_class.parse_id("chr20|63413555|C|T|.")).to eq([ "chr20", 63_413_555, "C", "T", nil ])
    expect(described_class.parse_id("chr7|5000|N|<DEL>|13000")).to eq([ "chr7", 5000, "N", "<DEL>", 13_000 ])
    expect(described_class.parse_id("chr2|10|N|N[chr2:321[|.")).to eq([ "chr2", 10, "N", "N[chr2:321[", nil ])
    expect(described_class.parse_id("rs121918506")).to be_nil
    expect(described_class.parse_id("")).to be_nil
  end

  it "stops on a table that is not Exomiser's" do
    plant(2_000)
    answer = tables([])
    File.write(answer["variants_path"], "chrom\tpos\n20\t1\n")
    allow(BioServiceClient).to receive(:exomiser).and_return(answer)

    expect { described_class.new(run).annotate! }.to raise_error(RunAnnotator::StageError, /lacks RANK/)
  end
end
