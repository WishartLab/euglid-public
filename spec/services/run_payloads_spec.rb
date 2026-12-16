require "rails_helper"

# A run annotated in reference mode keeps its catalog fields only in the shared
# cache and reads them through these helpers. Each one has to give what a full
# copy on the run would have given, the run's own fields winning, and fall back to
# exactly the old behaviour for a run with no base.
RSpec.describe RunPayloads do
  let(:snapshot) { "v1:a67f145f0353cfc3aabb1d7b23fbd1a7" }   # a letter after the colon, as real ones have
  let(:run) do
    job = Job.create!(job_type: :vcf_file, status: :running)
    AnalysisRun.create!(job: job, assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
                        annotation_provider: AnalysisRun::PROVIDER_NATIVE, study_design: AnalysisRun::SINGLETON,
                        tool_versions: { "_annotation_base" => { "snapshot" => snapshot } })
  end

  def allele!(pos)
    allele = Allele.create!(
      assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION, chromosome_accession: "NC_000001.11",
      chrom_label: "chr1", pos: pos, end_pos: pos, ref: "A", alt: "G", variant_class: Allele::SNV,
      allele_hash: Allele.canonical_hash(assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
                                         chromosome_accession: "NC_000001.11", pos: pos, ref: "A", alt: "G"),
      created_at: Time.current
    )
    RunVariant.create!(analysis_run_id: run.id, allele_id: allele.id)
    allele
  end

  # The snapshot is positional: with a keyword here, Ruby 3 reads a braceless
  # string-keyed payload as keywords too.
  def base!(allele, payload, at = snapshot)
    AlleleAnnotation.create!(allele: allele, analysis_run_id: nil, source_key: described_class::SOURCE,
                             catalog_snapshot: at, payload: payload)
  end

  def own!(allele, payload)
    AlleleAnnotation.create!(allele: allele, analysis_run: run, source_key: described_class::SOURCE, payload: payload)
  end

  describe ".fetch" do
    it "reads the base under the run's own fields, which win" do
      only_base = allele!(100)
      both = allele!(200)
      base!(only_base, "gnomad_exome_all" => 0.2, "gene_symbol" => "SCN1A")
      base!(both, "gnomad_exome_all" => 0.3, "spliceai_ds_max" => 0.1)
      own!(both, "spliceai_ds_max" => 0.9, "acmg_classification" => "uncertain_significance")

      expect(described_class.fetch(run, [ only_base.id, both.id ])).to eq(
        only_base.id => { "gnomad_exome_all" => 0.2, "gene_symbol" => "SCN1A" },
        both.id => { "gnomad_exome_all" => 0.3, "spliceai_ds_max" => 0.9, "acmg_classification" => "uncertain_significance" }
      )
    end

    it "ignores the cache rows of any other snapshot" do
      allele = allele!(100)
      base!(allele, { "gnomad_exome_all" => 0.5 }, "v1:another")

      expect(described_class.fetch(run, [ allele.id ])).to eq({})
    end

    it "reads only the run's own rows for a run with no base" do
      run.update!(tool_versions: {})
      allele = allele!(100)
      base!(allele, "gnomad_exome_all" => 0.2)
      own!(allele, "gene_symbol" => "SCN1A")

      expect(described_class.fetch(run, [ allele.id ])).to eq(allele.id => { "gene_symbol" => "SCN1A" })
    end
  end

  describe ".field_sql" do
    def read(key)
      sql = <<~SQL.squish
        SELECT a.pos, #{described_class.field_sql('aa', 'aab', ActiveRecord::Base.connection.quote(key))}
          FROM run_variants rv JOIN alleles a ON a.id = rv.allele_id
          LEFT JOIN allele_annotations aa ON aa.allele_id = rv.allele_id AND aa.analysis_run_id = rv.analysis_run_id
          #{described_class.base_join_sql(run, 'aab', 'rv.allele_id')}
         WHERE rv.analysis_run_id = #{run.id} ORDER BY a.pos
      SQL
      ActiveRecord::Base.connection.select_rows(sql).to_h
    end

    it "reads the run's own key, else the base's, else nothing" do
      base!(allele!(100), "gnomad_exome_all" => 0.2)
      both = allele!(200)
      base!(both, "gnomad_exome_all" => 0.3)
      own!(both, "gnomad_exome_all" => 0.4)
      allele!(300)

      expect(read("gnomad_exome_all")).to eq(100 => "0.2", 200 => "0.4", 300 => nil)
    end

    it "lets an explicit null on the run's own row stand, as base || own would" do
      both = allele!(100)
      base!(both, "clinvar_clnsig" => "Pathogenic")
      own!(both, "clinvar_clnsig" => nil)

      expect(read("clinvar_clnsig")).to eq(100 => nil)
    end
  end

  describe ".base_join_template" do
    # The snapshot is a bind here, because SQL sanitized with named binds afterwards
    # would read ":a67f…" inside an inlined literal as a bind of its own.
    it "survives a second round of named-bind sanitizing" do
      base!(allele!(100), "gnomad_exome_all" => 0.2)
      sql = <<~SQL.squish
        SELECT count(*) FROM run_variants rv
        #{described_class.base_join_template('aab', 'rv.allele_id')}
        WHERE rv.analysis_run_id = :run_id AND aab.allele_id IS NOT NULL
      SQL
      count = ActiveRecord::Base.connection.select_value(
        ApplicationRecord.sanitize_sql_array([ sql, { run_id: run.id, **described_class.base_binds(run) } ])
      )

      expect(count).to eq(1)
    end
  end

  describe ".materialize!" do
    it "gives each allele in scope a row of its own, the base under what the row already held" do
      candidate = allele!(100)
      held = allele!(200)
      other = allele!(300)
      base!(candidate, "gnomad_exome_all" => 0.001)
      base!(held, "gnomad_exome_all" => 0.002, "gene_symbol" => "OLD")
      base!(other, "gnomad_exome_all" => 0.003)
      own!(held, "gene_symbol" => "SCN1A", "acmg_criteria" => [ "PM2" ])

      scope = run.run_variants.where(allele_id: [ candidate.id, held.id ])
      2.times { described_class.materialize!(run, scope) }

      rows = AlleleAnnotation.where(analysis_run_id: run.id).pluck(:allele_id, :payload).to_h
      expect(rows).to eq(
        candidate.id => { "gnomad_exome_all" => 0.001 },
        held.id => { "gnomad_exome_all" => 0.002, "gene_symbol" => "SCN1A", "acmg_criteria" => [ "PM2" ] }
      )
    end

    it "does nothing for a run with no base" do
      run.update!(tool_versions: {})
      base!(allele!(100), "gnomad_exome_all" => 0.001)

      expect(described_class.materialize!(run, run.run_variants)).to eq(0)
      expect(AlleleAnnotation.where(analysis_run_id: run.id)).to be_empty
    end
  end

  # Pruning a run's base would empty it, whatever its last receipt names: after a
  # SOURCES=spliceai pass the receipt names the SpliceAI-only snapshot.
  it "keeps a run's base snapshot out of the cache prune" do
    run.update!(tool_versions: { "_annotation_base" => { "snapshot" => snapshot },
                                 "_annotate" => { "cache" => { "snapshot" => "v1:spliceai-only" } } })
    base!(allele!(100), "gnomad_exome_all" => 0.2).update_columns(updated_at: 1.month.ago)

    expect(AnnotationCache.referenced_snapshots).to include(snapshot, "v1:spliceai-only")
    expect(AnnotationCache.prune!(dry_run: true)["prunable"]).not_to have_key(snapshot)
  end
end
