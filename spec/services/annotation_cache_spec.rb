require "rails_helper"

# F14. Alleles are global and deduplicated; annotations were not. Roughly 93% of a
# trio's alleles are common variants, so the next trio paid ANNOVAR and a tabix
# seek per source to re-derive what the pipeline already held.
#
# The two things that make a cache safe here are the ones tested hardest: a cached
# payload must be tied to the catalogs that produced it, and a cache row must never
# be visible to a filter pass.
RSpec.describe AnnotationCache do
  def make_allele(pos)
    hash = Allele.canonical_hash(assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
      chromosome_accession: "NC_000001.11", pos: pos, ref: "A", alt: "G")
    Allele.create!(assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
      chromosome_accession: "NC_000001.11", chrom_label: "chr1", pos: pos, end_pos: pos,
      ref: "A", alt: "G", allele_hash: hash, variant_class: Allele::SNV)
  end

  # Two sources answering, in the shape /variants/annotate reports them.
  def sources(annovar_splicing: 10, gnomad_catalog: "all 24 contigs")
    {
      "consequence" => { "status" => "ok", "fields" => %w[typeseq effect],
                         "catalog" => "ANNOVAR hg38_refGeneWithVer",
                         "splicing_threshold" => annovar_splicing,
                         "processed" => 100, "matched" => 90, "seconds" => 3.2 },
      "gnomad_exomes" => { "status" => "ok", "fields" => %w[gnomad_exome_all],
                           "catalog" => gnomad_catalog,
                           "processed" => 100, "matched" => 40, "seconds" => 1.1 }
    }
  end

  describe "the fingerprint" do
    it "is stable across batches of the same run" do
      first = described_class.fingerprint(sources)
      # Same catalogs, different per-batch counts — the same snapshot.
      second = described_class.fingerprint(
        sources.transform_values { |s| s.merge("processed" => 25_000, "seconds" => 40.0) }
      )
      expect(second).to eq(first)
    end

    it "changes when a catalog is rebuilt" do
      expect(described_class.fingerprint(sources(gnomad_catalog: "gnomAD v4.2")))
        .not_to eq(described_class.fingerprint(sources))
    end

    it "changes when a setting that changes the answers changes" do
      # ANNOVAR's splicing window is the one that does: the same variant is
      # `splicing` at 10 bp and `intronic` at 2.
      expect(described_class.fingerprint(sources(annovar_splicing: 2)))
        .not_to eq(described_class.fingerprint(sources))
    end

    it "changes when a source drops out" do
      partial = sources.merge(
        "gnomad_exomes" => sources["gnomad_exomes"].merge("status" => "unavailable")
      )
      expect(described_class.fingerprint(partial)).not_to eq(described_class.fingerprint(sources))
    end

    it "is nil when nothing answered, so nothing is cached against it" do
      failed = sources.transform_values { |s| s.merge("status" => "error") }
      expect(described_class.fingerprint(failed)).to be_nil
      expect(described_class.new(nil)).not_to be_usable
    end
  end

  describe "storing and fetching" do
    let(:snapshot) { described_class.fingerprint(sources) }
    let(:cache) { described_class.new(snapshot) }
    let(:allele) { make_allele(1_000) }

    it "serves back exactly what was stored" do
      cache.store!(allele.id => { "typeseq" => "exonic", "gnomad_exome_all" => 0.001 })

      expect(cache.fetch([ allele.id ]))
        .to eq(allele.id => { "typeseq" => "exonic", "gnomad_exome_all" => 0.001 })
    end

    it "misses at a different snapshot rather than serving stale catalogs" do
      cache.store!(allele.id => { "gnomad_exome_all" => 0.001 })
      rebuilt = described_class.new(described_class.fingerprint(sources(gnomad_catalog: "v4.2")))

      expect(rebuilt.fetch([ allele.id ])).to eq({})
    end

    it "distinguishes a cached empty answer from a miss" do
      # A source that looked and found nothing wrote `{}`. That is an answer, and
      # re-deriving it is the waste this exists to avoid.
      cache.store!(allele.id => {})
      other = make_allele(2_000)

      fetched = cache.fetch([ allele.id, other.id ])
      expect(fetched).to have_key(allele.id)
      expect(fetched[allele.id]).to eq({})
      expect(fetched).not_to have_key(other.id)
    end

    it "reports how many rows it wrote, and writes them as cache rows" do
      other = make_allele(2_000)

      expect(cache.store!(allele.id => { "typeseq" => "exonic" }, other.id => {})).to eq(2)
      rows = AlleleAnnotation.where(allele_id: [ allele.id, other.id ])
      expect(rows.pluck(:analysis_run_id, :catalog_snapshot).uniq).to eq([ [ nil, snapshot ] ])
    end

    it "keeps one row per allele per snapshot however often it is stored" do
      3.times { cache.store!(allele.id => { "typeseq" => "exonic" }) }

      rows = AlleleAnnotation.where(allele_id: allele.id, analysis_run_id: nil)
      expect(rows.count).to eq(1)
    end

    it "replaces rather than merges, so a partial run cannot accumulate" do
      cache.store!(allele.id => { "typeseq" => "exonic", "gnomad_exome_all" => 0.001 })
      cache.store!(allele.id => { "typeseq" => "intronic" })

      # No payload any single catalog state produced would carry both.
      expect(cache.fetch([ allele.id ])[allele.id]).to eq("typeseq" => "intronic")
    end

    it "does nothing at all without a snapshot" do
      unusable = described_class.new(nil)

      expect(unusable.store!(allele.id => { "typeseq" => "exonic" })).to eq(0)
      expect(unusable.fetch([ allele.id ])).to eq({})
      expect(AlleleAnnotation.where(analysis_run_id: nil).count).to eq(0)
    end
  end

  describe "pruning what nothing can use" do
    # A catalog rebuild changes the fingerprint, and every row at the old one is
    # dead the moment no run references it. Nothing removed them, so a year of
    # gnomAD, dbNSFP and VEP releases meant one full copy of the annotation set
    # per rebuild, kept forever, with nothing that would ever read it.
    def cached_at(snapshot, allele, written: 1.week.ago)
      described_class.new(snapshot).store!(allele.id => { "typeseq" => "exonic" })
      AlleleAnnotation.where(analysis_run_id: nil, catalog_snapshot: snapshot)
                      .update_all(updated_at: written)
    end

    def run_referencing(snapshot)
      job = Job.create!(job_type: :vcf_file, status: :completed)
      AnalysisRun.create!(job: job, assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
                          annotation_provider: AnalysisRun::PROVIDER_NATIVE,
                          study_design: AnalysisRun::SINGLETON,
                          tool_versions: { "_annotate" => { "cache" => { "snapshot" => snapshot } } })
    end

    it "reports before it deletes" do
      cached_at("v1:old", make_allele(4_000))

      result = described_class.prune!
      expect(result["rows"]).to eq(1)
      expect(result["deleted"]).to eq(0)
      expect(AlleleAnnotation.where(analysis_run_id: nil).count).to eq(1)
    end

    it "deletes a snapshot no run references" do
      cached_at("v1:old", make_allele(4_100))

      expect { described_class.prune!(dry_run: false) }
        .to change { AlleleAnnotation.where(analysis_run_id: nil).count }.from(1).to(0)
    end

    it "keeps a snapshot a run still points at" do
      cached_at("v1:live", make_allele(4_200))
      run_referencing("v1:live")

      described_class.prune!(dry_run: false)
      expect(AlleleAnnotation.where(analysis_run_id: nil, catalog_snapshot: "v1:live").count).to eq(1)
    end

    it "keeps recent rows whatever their snapshot" do
      # A run learns its snapshot from the first batch and does not record it on
      # the run until the receipt is written. For the length of an annotation
      # there are live cache rows no run points at yet, and pruning must not take
      # them out from under it.
      cached_at("v1:inflight", make_allele(4_300), written: 1.minute.ago)

      described_class.prune!(dry_run: false)
      expect(AlleleAnnotation.where(catalog_snapshot: "v1:inflight").count).to eq(1)
    end

    it "says which snapshots are referenced and which are not" do
      cached_at("v1:live", make_allele(4_400))
      cached_at("v1:old", make_allele(4_500))
      run_referencing("v1:live")

      inventory = described_class.inventory.index_by { |e| e["snapshot"] }
      expect(inventory["v1:live"]["referenced"]).to be(true)
      expect(inventory["v1:old"]["referenced"]).to be(false)
    end
  end

  describe "invisibility to the cascade" do
    it "is never joined by a filter pass" do
      # The guarantee is structural: FilterSetEvaluator joins
      # `aa.analysis_run_id = run_variants.analysis_run_id`, and NULL is not equal
      # to a run id. Asserted through the evaluator rather than by reading the SQL,
      # because it is the behaviour that matters — a cache row must not be able to
      # change what any pass matches.
      job = Job.create!(job_type: :vcf_file, status: :running)
      run = AnalysisRun.create!(
        job: job, assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
        annotation_provider: AnalysisRun::PROVIDER_NATIVE,
        study_design: AnalysisRun::SINGLETON,
        available_fields: %w[gnomad_exome_all]
      )
      allele = make_allele(3_000)
      RunVariant.create!(analysis_run: run, allele: allele)

      # Cached: rare. Nothing run-scoped at all.
      described_class.new(described_class.fingerprint(sources))
                     .store!(allele.id => { "gnomad_exome_all" => 0.0001 })

      result = FilterSetEvaluator.new(
        run, { "field" => "gnomad_exome_all", "op" => "lt", "value" => 0.01 }
      ).evaluate

      # Reading the cache row would surface it. The run carries no annotation, so
      # the correct answer is that nothing matches.
      expect(result.count).to eq(0)
    end
  end
end
