require "rails_helper"

# bcftools splits multi-allelic sites into one record per ALT, and the pre-split
# record survives only in the OLD_REC tag that `--old-rec-tag` writes. That flag
# landed in bcftools 1.16. Below it the ingest counted this row's ALTs, found one,
# and recorded `multi_allelic = false` — a definite statement about a site nobody
# examined, on every row of every normalized file.
#
# It is the pipeline's central mistake in a column rather than a catalog: an
# absence rendered as a negative answer.
RSpec.describe "multi_allelic when nobody could look" do
  def ingest(normalization_status:, old_rec: nil)
    vcf = Tempfile.new([ "in", ".vcf" ])
    info = old_rec ? "OLD_REC=#{old_rec}" : "."
    header = old_rec ? %(##INFO=<ID=OLD_REC,Number=1,Type=String,Description="pre-split">\n) : ""
    vcf.write(<<~VCF)
      ##fileformat=VCFv4.2
      ##contig=<ID=chr1,length=248956422>
      ##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
      #{header}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1
      chr1\t770000\t.\tA\tG\t60\tPASS\t#{info}\tGT\t0/1
    VCF
    vcf.close

    job = Job.create!(job_type: :vcf_file, status: :running,
                      genome_filename: "in.vcf", genome_file_path: vcf.path)
    VcfTableIngester.new(job, normalization_status: normalization_status).ingest!
  end

  it "records nil, not false, for a split file whose pre-split record is gone" do
    run = ingest(normalization_status: VcfNormalizer::FAIL_CLOSED)

    expect(run.run_variants.first.multi_allelic).to be_nil
  end

  it "does not offer the field a run cannot answer" do
    # A field that is unknown on every row is not one a pass can filter on. The
    # cascade then reports NOT EVALUATED instead of matching every row of the file.
    run = ingest(normalization_status: VcfNormalizer::FAIL_CLOSED)

    expect(run.available_fields).not_to include("multi_allelic")
    result = FilterSetEvaluator.new(
      run, { "field" => "multi_allelic", "op" => "eq", "value" => false }
    ).evaluate
    expect(result).not_to be_evaluable
    expect(result.unavailable).to include("field:multi_allelic")
  end

  it "believes the pre-split record where bcftools recorded one" do
    run = ingest(normalization_status: VcfNormalizer::FAIL_CLOSED,
                 old_rec: "chr1|770000|A|G,T|1")

    expect(run.run_variants.first.multi_allelic).to be(true)
    expect(run.available_fields).to include("multi_allelic")
  end

  it "reads the row itself when the file was never split" do
    # `input_trusted` means nothing rewrote the record, so its ALT count is the
    # caller's own and answering from it is not a guess.
    run = ingest(normalization_status: nil)

    expect(run.run_variants.first.multi_allelic).to be(false)
    expect(run.available_fields).to include("multi_allelic")
  end
end
