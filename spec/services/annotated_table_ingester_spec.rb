require "rails_helper"
require "tmpdir"

# Producer B — the path every real submission takes today. The header is built from
# AnnotationProfiles::TcagAnnovar.canonical_columns rather than a static fixture, so
# these tests move with the profile instead of silently drifting from it.
#
# The behaviour that matters most is the last example: a `./.` sample must ingest as
# `missing`, never `hom_ref`. That single distinction is what the de novo guard
# stands on downstream — a no-call cannot prove a parent lacks the allele.
RSpec.describe AnnotatedTableIngester do
  COLUMNS = AnnotationProfiles::TcagAnnovar.canonical_columns
  PROBAND = "NEWGS01_C_00_0001".freeze
  MOTHER  = "NEWGS01_M_00_0002".freeze
  FATHER  = "NEWGS01_F_00_0003".freeze

  before { AnnotationProfiles::TcagAnnovar.upsert! }
  around { |example| Dir.mktmpdir { |tmp| @tmp = tmp; example.run } }

  # A het proband on a confident hom-ref background, with enough of the long tail
  # populated to prove each role lands in its own table.
  def default_values
    {
      "#CHROM" => "chr1", "start" => "1000", "end" => "1000",
      "ref_allele" => "A", "alt_allele" => "G", "var_type" => "snv",
      "Original_VCFKEY" => "chr1:1000:A:G", "MULTI_ALLELIC" => "0",
      "FILTER" => "PASS", "DP" => "42", "VQSLOD" => "12.5", "QD" => "18.2",
      "GQ_MEAN" => "55.0", "culprit" => "MQ",
      "DNG_exact:PP_DNM" => "0.98", "DNG_confidence" => "HIGH",
      "typeseq" => "exonic", "effect" => "nonsynonymous SNV", "gene_symbol" => "SCN2A",
      "gnomAD_exome_ALL" => "0.0001", "CADD_phred" => "32.0", "sift_score" => "0.01"
    }.merge(sample_block(PROBAND, zyg: "het",     gt: "0/1", ad: [ 20, 22 ], gq: 60))
     .merge(sample_block(MOTHER,  zyg: "hom-ref", gt: "0/0", ad: [ 40, 0 ],  gq: 55))
     .merge(sample_block(FATHER,  zyg: "hom-ref", gt: "0/0", ad: [ 38, 0 ],  gq: 51))
  end

  def sample_block(name, zyg:, gt:, ad:, gq:)
    {
      "#{name}:Zygosity" => zyg, "#{name}:GT_PostNorm" => gt, "#{name}:Genotype" => "A/G",
      "#{name}:DP" => (ad[0] + ad[1]).to_s, "#{name}:AD_REF" => ad[0].to_s,
      "#{name}:AD_ALT" => ad[1].to_s, "#{name}:GQ" => gq.to_s, "#{name}:PL" => "0,30,300"
    }
  end

  def write_table(rows)
    path = File.join(@tmp, "annotated.tsv")
    body = rows.map { |v| COLUMNS.map { |c| v.fetch(c, "").to_s }.join("\t") }
    File.write(path, ([ COLUMNS.join("\t") ] + body).join("\n") + "\n")
    path
  end

  def ingest(rows = [ default_values ])
    job = Job.create!(job_type: :annotated_table, status: :running,
                      genome_file_path: write_table(rows))
    described_class.new(job).ingest!
  end

  describe "format resolution and study design" do
    it "resolves the TCAG profile and records it as an external-table run" do
      run = ingest

      expect(run.annotation_profile.key).to eq(AnnotationProfiles::TcagAnnovar::KEY)
      expect(run.annotation_provider).to eq(AnalysisRun::PROVIDER_EXTERNAL)
      expect(run.records_in).to eq(1)
      expect(run.records_loaded).to eq(1)
      expect(run.records_rejected).to eq(0)
    end

    it "suggests pedigree roles from the _C_/_M_/_F_ sample ids" do
      run = ingest

      expect(run.study_design).to eq(AnalysisRun::TRIO)
      expect(run.samples.order(:ordinal).pluck(:name, :pedigree_role)).to eq(
        [ [ PROBAND, "proband" ], [ MOTHER, "mother" ], [ FATHER, "father" ] ]
      )
    end

    it "rejects a table no profile recognizes rather than mis-ingesting it" do
      path = File.join(@tmp, "mystery.tsv")
      File.write(path, "colA\tcolB\n1\t2\n")
      job = Job.create!(job_type: :annotated_table, status: :running, genome_file_path: path)

      expect { described_class.new(job).ingest! }
        .to raise_error(VariantTableIngester::UnrecognizedFormat, /no annotation profile matches/)
    end
  end

  describe "column roles land in their own tables" do
    let(:run) { ingest }
    let(:allele) { run.alleles.first }
    let(:run_variant) { run.run_variants.first }

    it "routes locus columns to alleles" do
      expect(allele).to have_attributes(
        chrom_label: "chr1", pos: 1000, ref: "A", alt: "G", variant_class: Allele::SNV
      )
      expect(allele.chromosome_accession).to eq(Grch38Contigs.accession_for("chr1"))
    end

    it "routes site QC to typed run_variants columns" do
      expect(run_variant).to have_attributes(
        filter_status: "PASS", site_depth: 42, vqslod: 12.5, qd: 18.2,
        culprit: "MQ", multi_allelic: false
      )
    end

    it "routes DeNovoGear results to the derived columns" do
      expect(run_variant).to have_attributes(pp_dnm: 0.98, dng_confidence: "HIGH")
    end

    it "routes the long tail to the annotation payload, typed" do
      payload = run.allele_annotations.first.payload

      expect(payload).to include("typeseq" => "exonic", "gene_symbol" => "SCN2A")
      expect(payload["gnomad_exome_all"]).to eq(0.0001)
      expect(payload["cadd_phred"]).to eq(32.0)
    end

    it "routes per-sample columns to variant_calls" do
      call = run.variant_calls.joins(:sample).find_by(samples: { name: PROBAND })

      expect(call).to have_attributes(
        zygosity: VariantCall::HET, genotype: "0/1", depth: 42,
        allele_depth_ref: 20, allele_depth_alt: 22, genotype_quality: 60
      )
    end

    it "lists only fields the table actually carried" do
      expect(run.available_fields).to include("vqslod", "typeseq", "gnomad_exome_all", "zygosity")
      expect(run.available_fields).not_to include("erds_50percOverlap")
    end
  end

  describe "the no-call guard at ingest" do
    it "ingests a ./. parent as missing, never as hom_ref" do
      values = default_values.merge(sample_block(FATHER, zyg: "", gt: "./.", ad: [ 0, 0 ], gq: 0))
      run = ingest([ values ])

      father_call = run.variant_calls.joins(:sample).find_by(samples: { name: FATHER })
      expect(father_call.zygosity).to eq(VariantCall::MISSING)
      expect(father_call.zygosity).not_to eq(VariantCall::HOM_REF)
    end

    it "emits a call row for every sample, including a confident hom-ref" do
      run = ingest
      expect(run.variant_calls.count).to eq(3)
      expect(run.variant_calls.where(zygosity: VariantCall::HOM_REF).count).to eq(2)
    end
  end

  describe "multiple rows" do
    it "dedupes alleles globally while keeping one run_variant per site" do
      second = default_values.merge("start" => "2000", "end" => "2000",
                                    "Original_VCFKEY" => "chr1:2000:A:G")
      run = ingest([ default_values, second ])

      expect(run.records_loaded).to eq(2)
      expect(run.run_variants.count).to eq(2)
      expect(run.variant_calls.count).to eq(6)
      expect(Allele.where(allele_hash: run.alleles.pluck(:allele_hash)).count).to eq(2)
    end
  end
end
