require "rails_helper"

# F15. COPY is 2.4x faster than insert_all on the two tables that dominate an
# ingest, and the way it goes wrong is silent: text format needs backslash, tab
# and newline escaped by hand, and a value that is mangled rather than rejected
# lands in the database looking plausible.
#
# So this spec is mostly about fidelity, not speed. Every awkward value the real
# tables actually carry is round-tripped: a `culprit` naming two annotations, a
# phred_likelihoods string, a jsonb payload, and the distinction the pipeline
# depends on most — NULL versus empty string.
RSpec.describe BulkCopy do
  let(:run) do
    job = Job.create!(job_type: :vcf_file, status: :running)
    AnalysisRun.create!(job: job, assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
                        annotation_provider: AnalysisRun::PROVIDER_NATIVE,
                        study_design: AnalysisRun::SINGLETON)
  end

  # Above MIN_ROWS, or the helper falls back to insert_all and tests nothing.
  def allele_rows(count, first: {})
    now = Time.current
    (0...count).map do |i|
      pos = 700_000 + i
      hash = Allele.canonical_hash(assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
        chromosome_accession: "NC_000001.11", pos: pos, ref: "A", alt: "G")
      row = { assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
              chromosome_accession: "NC_000001.11", chrom_label: "chr1",
              pos: pos, end_pos: pos, ref: "A", alt: "G",
              allele_hash: hash, variant_class: Allele::SNV, created_at: now }
      i.zero? ? row.merge(first) : row
    end
  end

  def copy_alleles(rows) = described_class.insert_all(Allele, rows, unique_by: :allele_hash)

  it "writes every row, with the values it was given" do
    rows = allele_rows(300)
    expect(copy_alleles(rows)).to eq(300)

    written = Allele.where(chrom_label: "chr1", pos: 700_000...700_300)
    expect(written.count).to eq(300)
    expect(written.order(:pos).first.allele_hash).to eq(rows.first[:allele_hash])
  end

  describe "values that break a hand-rolled escape" do
    # One row of the batch carries the awkward value; the rest are ordinary, which
    # is also how it would arrive in a real file.
    def round_trip(column, value)
      copy_alleles(allele_rows(300, first: { column => value }))
      # By position, never by the column under test — filtering on the value being
      # round-tripped would quietly select a different row and pass.
      Allele.find_by!(pos: 700_000).public_send(column)
    end

    it "keeps a tab inside a value from becoming a column break" do
      expect(round_trip(:chrom_label, "chr1\tchr2")).to eq("chr1\tchr2")
    end

    it "keeps a newline inside a value from becoming a row break" do
      expect(round_trip(:chrom_label, "chr1\nchr2")).to eq("chr1\nchr2")
    end

    it "keeps a backslash literal rather than reading it as an escape" do
      expect(round_trip(:chrom_label, "chr1\\N")).to eq("chr1\\N")
    end

    it "keeps quotes and commas" do
      expect(round_trip(:chrom_label, %Q{a,"b",c})).to eq(%Q{a,"b",c})
    end

    it "keeps a carriage return" do
      expect(round_trip(:chrom_label, "chr1\r\n")).to eq("chr1\r\n")
    end

    it "keeps non-ASCII intact" do
      expect(round_trip(:chrom_label, "chrλ—1")).to eq("chrλ—1")
    end
  end

  describe "NULL is not the empty string" do
    # The distinction the pipeline turns on. `zygosity` NULL means chrM, where E9
    # deliberately declines to assert one; an empty string there would read as a
    # value nobody wrote.
    it "stores nil as NULL and an empty string as an empty string" do
      copy_alleles(allele_rows(300, first: { chrom_label: nil }))
      expect(Allele.order(:pos).where(chrom_label: nil).count).to eq(1)

      copy_alleles(allele_rows(300, first: { chrom_label: "" })
                     .each_with_index.map { |r, i| r.merge(pos: 800_000 + i, end_pos: 800_000 + i,
                       allele_hash: "empty-#{i}") })
      expect(Allele.where(allele_hash: "empty-0").first.chrom_label).to eq("")
    end
  end

  describe "conflict handling matches insert_all" do
    it "ignores a row whose unique key is already present" do
      rows = allele_rows(300)
      copy_alleles(rows)
      expect { copy_alleles(rows) }.not_to change(Allele, :count)
    end

    it "still writes the rows that do not conflict" do
      copy_alleles(allele_rows(300))
      extended = allele_rows(400)          # first 300 are the same alleles

      expect { copy_alleles(extended) }.to change(Allele, :count).by(100)
    end
  end

  describe "typed columns" do
    let(:sample) { Sample.create!(analysis_run: run, name: "S1", ordinal: 0) }

    def call_rows(count, first: {})
      alleles = allele_rows(count)
      copy_alleles(alleles)
      ids = Allele.where(allele_hash: alleles.map { |a| a[:allele_hash] }).order(:pos).pluck(:id)
      ids.each_with_index.map do |allele_id, i|
        row = { analysis_run_id: run.id, sample_id: sample.id, allele_id: allele_id,
                genotype: "0/1", zygosity: "het", phased: false, depth: 30,
                genotype_quality: 99, vaf: 0.5, format_fields: {} }
        i.zero? ? row.merge(first) : row
      end
    end

    def copy_calls(rows) = described_class.insert_all(VariantCall, rows, unique_by: %i[sample_id allele_id])

    it "round-trips booleans, floats and jsonb" do
      copy_calls(call_rows(300, first: {
        phased: true, vaf: 0.03125,
        format_fields: { "PL" => "0,30,300", "note" => %Q{has "quotes", a\ttab and a\nnewline} }
      }))

      written = VariantCall.joins(:allele).order("alleles.pos").first
      expect(written.phased).to be(true)
      expect(written.vaf).to eq(0.03125)
      expect(written.format_fields["PL"]).to eq("0,30,300")
      expect(written.format_fields["note"]).to eq(%Q{has "quotes", a\ttab and a\nnewline})
    end

    it "keeps a null zygosity null, which is what chrM means" do
      copy_calls(call_rows(300, first: { zygosity: nil, genotype: "0/1" }))

      written = VariantCall.joins(:allele).order("alleles.pos").first
      expect(written.zygosity).to be_nil
      expect(written.genotype).to eq("0/1")
    end
  end

  describe "the small-batch path" do
    it "falls back to insert_all below the threshold, with the same result" do
      rows = allele_rows(3)
      expect(described_class::MIN_ROWS).to be > 3

      expect(copy_alleles(rows)).to eq(3)
      expect(Allele.where(allele_hash: rows.map { |r| r[:allele_hash] }).count).to eq(3)
    end

    it "does nothing, and says so, for an empty batch" do
      expect(copy_alleles([])).to eq(0)
    end
  end

  describe "copying straight into the table" do
    it "writes the rows, small batches included, with no staging table" do
      rows = allele_rows(3)

      expect(described_class.copy!(Allele, rows)).to eq(3)
      expect(Allele.where(allele_hash: rows.map { |r| r[:allele_hash] }).pluck(:pos)).to match_array(rows.map { |r| r[:pos] })
    end

    # It is for rows that cannot already exist. If one does, the guarantee was
    # false, and the batch must fail rather than lose or duplicate a row.
    it "raises on a row that conflicts, instead of skipping it" do
      rows = allele_rows(3)
      described_class.copy!(Allele, rows)

      # The raw connection's COPY raises PG's own error; ActiveRecord never sees it.
      expect { described_class.copy!(Allele, rows.first(1)) }.to raise_error(PG::UniqueViolation)
    end

    it "does nothing for an empty batch" do
      expect(described_class.copy!(Allele, [])).to eq(0)
    end
  end
end
