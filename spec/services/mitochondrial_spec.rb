require "rails_helper"

# chrM, and the two things that were wrong about it (E9).
#
# A mitochondrial variant got a gene symbol and **no frequency at all** — the
# nuclear gnomAD catalogs cover chr1-22, X and Y, so every rarity predicate written
# as `lt_or_null` passed it. And the ingester asserted a zygosity for a locus that
# does not have one.
#
# The decision recorded for E9 was to **flag heteroplasmy rather than model it**:
# nothing here invents a zygosity, and nothing pretends a diploid rule transfers.
RSpec.describe "Mitochondrial variants" do
  def mito_payload(**overrides)
    {
      "typeseq" => "exonic", "effect" => "nonsynonymous SNV", "gene_symbol" => "MT-ND1",
      "mitochondrial" => true
    }.merge(overrides.transform_keys(&:to_s))
  end

  describe "PM2 on chrM" do
    # The bug. With no mitochondrial frequency and no nuclear one either, the old
    # rule reported "gnomAD was not queried" — true, and it meant every chrM
    # variant reached the cascade's rarity predicate with nothing to filter on.
    it "asks the mitochondrial catalog, not the nuclear one" do
      assessment = AcmgEvidence.assess(mito_payload("gnomad_mito_af_carrier" => 0.00001))

      pm2 = assessment.criteria.find { |c| c.code == "PM2" }
      expect(pm2).not_to be_nil
      expect(pm2.why).to include("mitochondrial genomes")
    end

    it "declines a common mitochondrial variant" do
      assessment = AcmgEvidence.assess(mito_payload("gnomad_mito_af_carrier" => 0.04))

      expect(assessment.codes).not_to include("PM2")
    end

    # Homozygosity is not a mitochondrial idea. The nuclear rule gates on a
    # homozygote count, and a missing nuclear field would have read as "no
    # homozygotes reported" — turning an absent lookup into supporting evidence.
    it "does not apply the no-homozygotes clause, and says so" do
      assessment = AcmgEvidence.assess(
        mito_payload("gnomad_mito_af_carrier" => 0.00001,
                     "gnomad_exome_nhomalt" => nil, "gnomad_genome_nhomalt" => nil)
      )

      pm2 = assessment.criteria.find { |c| c.code == "PM2" }
      expect(pm2.why).to include("Homozygosity is not a mitochondrial idea")
    end

    # Three states, as everywhere. A chrM variant gnomAD has never seen is not the
    # same as one nobody looked up.
    it "distinguishes a chrM variant the catalog has no record of" do
      assessment = AcmgEvidence.assess(mito_payload)

      expect(assessment.codes).not_to include("PM2")
      expect(assessment.not_evaluated["PM2"]).to include("no record of this chrM variant")
    end
  end

  describe "zygosity" do
    let(:job) do
      Job.create!(job_type: :vcf_file, status: :running,
                  genome_file_path: fixture_path)
    end
    let(:fixture_path) { Rails.root.join("tmp", "chrm_spec.vcf").to_s }

    before do
      File.write(fixture_path, <<~VCF)
        ##fileformat=VCFv4.2
        ##contig=<ID=chrM,length=16569>
        ##contig=<ID=chr1,length=248956422>
        ##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
        ##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allele depths">
        #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1
        chrM\t3243\t.\tA\tG\t500\tPASS\t.\tGT:AD\t0/1:900,100
        chr1\t100000\t.\tA\tG\t500\tPASS\t.\tGT:AD\t0/1:20,20
      VCF
    end

    after { FileUtils.rm_f(fixture_path) }

    # The heart of "flag it, don't model it". A caller emitting 0/1 on chrM is
    # describing a diploid model that does not apply: a 10% heteroplasmy and a true
    # heterozygote both arrive as "het", and only one of them is a real thing.
    it "records no zygosity for a chrM call, and keeps the raw genotype" do
      run = VcfTableIngester.new(job).ingest!
      mito = run.alleles.find_by(chrom_label: "chrM")
      call = VariantCall.find_by(analysis_run: run, allele: mito)

      expect(call.zygosity).to be_nil
      expect(call.genotype).to eq("0/1")       # nothing is lost
      # The measurement that does mean something here.
      expect(call.vaf).to be_within(0.001).of(0.1)
    end

    it "still records zygosity for everything that is diploid" do
      run = VcfTableIngester.new(job).ingest!
      nuclear = run.alleles.find_by(chrom_label: "chr1")
      call = VariantCall.find_by(analysis_run: run, allele: nuclear)

      expect(call.zygosity).to eq(VariantCall::HET)
    end
  end

  describe "the contig itself" do
    it "resolves chrM to the rCRS accession under every spelling" do
      %w[chrM M MT chrMT].each do |label|
        expect(Grch38Contigs.accession_for(label))
          .to eq(Grch38Contigs::MITOCHONDRIAL_ACCESSION)
      end
    end
  end
end
