require "rails_helper"

RSpec.describe GeneEvidenceRunAnnotator do
  it "joins gene, disease, HPO, MONDO, and constraint evidence into the allele payload" do
    job = Job.create!(job_type: :vcf_file, status: :running)
    run = AnalysisRun.create!(
      job: job, assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
      annotation_provider: AnalysisRun::PROVIDER_NATIVE, study_design: AnalysisRun::SINGLETON
    )
    allele = Allele.create!(
      assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
      chromosome_accession: "NC_000001.11", chrom_label: "chr1", pos: 100,
      end_pos: 100, ref: "A", alt: "G", variant_class: Allele::SNV,
      allele_hash: Allele.canonical_hash(
        assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
        chromosome_accession: "NC_000001.11", pos: 100, ref: "A", alt: "G"
      )
    )
    # Evidence stages read only the cascade's survivors, so a candidate is the
    # precondition rather than incidental setup.
    RunVariant.create!(analysis_run: run, allele: allele, first_pass_ordinal: 1)
    run.analysis_passes.create!(
      filter_set: FilterSet.create!(name: "t", version: 1, definition: { "all" => [] }),
      ordinal: 1, variant_count: 1, new_variant_count: 1
    )
    AlleleAnnotationWriter.new(run).merge!(allele.id => { "pext_gene_symbol" => "SCN2A" })

    ReferenceTerm.create!(ontology: "HP", term_id: "HP:0000001", name: "Direct phenotype")
    ReferenceTerm.create!(ontology: "HP", term_id: "HP:0000002", name: "Disease phenotype")
    ReferenceTerm.create!(ontology: "MONDO", term_id: "MONDO:0000001", name: "Test disorder")
    ReferenceTerm.create!(
      ontology: "MONDO", term_id: "MONDO:0000002", name: "Cross-referenced disorder",
      xrefs: [ "OMIM:123456" ]
    )

    # REQUIRED_SOURCES, not DIRECT_SOURCES: what the stage refuses to run without is
    # the larger set, and seeding only the summarised ones let a newly-required
    # source go unseeded here without any spec saying so.
    described_class::REQUIRED_SOURCES.each_with_index do |source, index|
      next if source == "hpo_disease_phenotype" # seeded below, with the links the tests assert on

      payload = source == "gnomad_constraint" ? {
        "lof.pLI" => "0.99", "lof.oe_ci.upper" => "0.12", "mis.z_score" => "4.1"
      } : {}
      ReferenceEvidenceRecord.create!(
        source: source, record_key: "#{source}-#{index}", gene_symbol: "SCN2A",
        disease_id: "MONDO:0000001", phenotype_id: "HP:0000001",
        classification: "supportive", payload: payload
      )
    end
    ReferenceEvidenceRecord.create!(
      source: "hpo_disease_phenotype", record_key: "disease-phenotype",
      disease_id: "MONDO:0000001", phenotype_id: "HP:0000002", classification: "TAS"
    )
    ReferenceEvidenceRecord.create!(
      source: "hpo_gene_disease", record_key: "omim-cross-reference", gene_symbol: "SCN2A",
      disease_id: "OMIM:123456", classification: "supportive"
    )

    receipt = described_class.new(
      run, vcf_path: Rails.root.join("spec/fixtures/variants/hg002_slice.vcf")
    ).annotate!
    payload = run.allele_annotations.find_by!(source_key: AlleleAnnotation::NATIVE_SOURCE).payload

    expect(receipt["alleles_matched"]).to eq(1)
    # Publishing to available_fields is what lets the cascade evaluate a gene
    # predicate rather than reporting it NOT EVALUATED, so it is part of the
    # contract, not bookkeeping.
    expect(run.reload.available_fields).to include(*(described_class::FIELDS - described_class::OMIM_FIELDS))
    # OMIM is licensed and optional. Without it the stage still runs, says so, and
    # leaves `omim_phenotypes` unpublished so a pass naming it is NOT EVALUATED.
    expect(run.available_fields).not_to include("omim_phenotypes")
    expect(receipt["omim"]).to start_with("not loaded")
    expect(payload).not_to have_key("omim_phenotypes")
    expect(payload["hpo_ids"]).to contain_exactly("HP:0000001", "HP:0000002")
    expect(payload["hpo_terms"]).to include("id" => "HP:0000002", "name" => "Disease phenotype")
    expect(payload["mondo_terms"]).to contain_exactly(
      { "id" => "MONDO:0000001", "name" => "Test disorder" },
      { "id" => "MONDO:0000002", "name" => "Cross-referenced disorder" }
    )
    expect(payload.dig("hpo_disease_phenotypes", "MONDO:0000001", "evidence")).to eq([ "TAS" ])
    expect(payload["gnomad_constraint_pli"]).to eq(0.99)
  end

  # gnomAD ships one constraint row per transcript and the scores differ between
  # them: for 47% of genes the row that happens to load first is not MANE Select.
  # PVS1 and PP2 read pLI and the missense z-score, so picking the wrong
  # transcript changes which criteria fire.
  it "reads constraint from the MANE Select transcript, not whichever row loaded first" do
    job = Job.create!(job_type: :vcf_file, status: :running)
    run = AnalysisRun.create!(
      job: job, assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
      annotation_provider: AnalysisRun::PROVIDER_NATIVE, study_design: AnalysisRun::SINGLETON
    )
    allele = Allele.create!(
      assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
      chromosome_accession: "NC_000002.12", chrom_label: "chr2", pos: 165_300_000,
      end_pos: 165_300_000, ref: "C", alt: "T", variant_class: Allele::SNV,
      allele_hash: Allele.canonical_hash(
        assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
        chromosome_accession: "NC_000002.12", pos: 165_300_000, ref: "C", alt: "T"
      )
    )
    RunVariant.create!(analysis_run: run, allele: allele, first_pass_ordinal: 1)
    run.analysis_passes.create!(
      filter_set: FilterSet.create!(name: "mane", version: 1, definition: { "all" => [] }),
      ordinal: 1, variant_count: 1, new_variant_count: 1
    )
    AlleleAnnotationWriter.new(run).merge!(allele.id => { "gene_symbol" => "SCN2A" })

    # Inserted first, so `order(:id).first` would take it.
    ReferenceEvidenceRecord.create!(
      source: "gnomad_constraint", record_key: "minor-transcript", gene_symbol: "SCN2A",
      payload: { "transcript" => "ENST00000424833", "canonical" => "false",
                 "mane_select" => "false", "lof.pLI" => "0.21",
                 "lof.oe_ci.upper" => "0.90", "mis.z_score" => "0.4" }
    )
    ReferenceEvidenceRecord.create!(
      source: "gnomad_constraint", record_key: "mane-transcript", gene_symbol: "SCN2A",
      payload: { "transcript" => "ENST00000375437", "canonical" => "true",
                 "mane_select" => "true", "lof.pLI" => "1.0",
                 "lof.oe_ci.upper" => "0.154", "mis.z_score" => "10.07" }
    )
    described_class::REQUIRED_SOURCES.each_with_index do |source, index|
      next if source == "gnomad_constraint"
      ReferenceEvidenceRecord.create!(source: source, record_key: "present-#{index}",
                                      gene_symbol: "SCN2A")
    end
    ReferenceTerm.create!(ontology: "HP", term_id: "HP:0000001", name: "Phenotype")
    ReferenceTerm.create!(ontology: "MONDO", term_id: "MONDO:0000001", name: "Disorder")

    described_class.new(run).annotate!
    payload = run.allele_annotations.find_by!(source_key: AlleleAnnotation::NATIVE_SOURCE).payload

    expect(payload["gnomad_constraint_pli"]).to eq(1.0)
    expect(payload["gnomad_constraint_loeuf"]).to eq(0.154)
    expect(payload["gnomad_constraint_mis_z"]).to eq(10.07)
  end
  # The summary is a property of the gene, not the allele, and alleles arrive in
  # position order — a 2,000-allele batch covers about 7 distinct genes on the
  # reference trio. Building it per allele computed the identical answer 286
  # times and re-queried the same genes on every batch they spanned, which was
  # most of the stage's runtime.
  #
  # Correctness cannot catch this: the per-allele version produced identical
  # payloads, just slowly. So the assertions are on the work done.
  # gnomAD's LoF curation is a verdict on one allele, not on a gene. Attaching it by
  # gene symbol — which is what every other source here does — turns "this variant is
  # not a loss of function" into "some variant in this gene is not", and PVS1 would
  # then withhold itself for every truncating variant in RERE on the strength of a
  # curation of one indel.
  describe "the LoF curation verdict, which is per variant and not per gene" do
    let(:run) do
      job = Job.create!(job_type: :vcf_file, status: :running)
      AnalysisRun.create!(
        job: job, assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
        annotation_provider: AnalysisRun::PROVIDER_NATIVE, study_design: AnalysisRun::SINGLETON
      )
    end

    def plant(pos:, ref:, alt:)
      hash = Allele.canonical_hash(
        assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
        chromosome_accession: "NC_000001.11", pos: pos, ref: ref, alt: alt
      )
      allele = Allele.create!(
        assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
        chromosome_accession: "NC_000001.11", chrom_label: "chr1", pos: pos,
        end_pos: pos + ref.length - 1, ref: ref, alt: alt,
        variant_class: ref.length == alt.length ? Allele::SNV : Allele::INDEL,
        allele_hash: hash
      )
      RunVariant.create!(analysis_run: run, allele: allele, first_pass_ordinal: 1)
      AlleleAnnotationWriter.new(run).merge!(allele.id => { "gene_symbol" => "RERE" })
      allele
    end

    def payload_for(allele)
      run.allele_annotations.find_by!(allele_id: allele.id,
                                      source_key: AlleleAnnotation::NATIVE_SOURCE).payload
    end

    before do
      run.analysis_passes.create!(
        filter_set: FilterSet.create!(name: "t", version: 1, definition: { "all" => [] }),
        ordinal: 1, variant_count: 1, new_variant_count: 1
      )
      ReferenceTerm.find_or_create_by!(ontology: "HP", term_id: "HP:0000001") { |t| t.name = "P" }
      ReferenceTerm.find_or_create_by!(ontology: "MONDO", term_id: "MONDO:0000001") { |t| t.name = "D" }
      described_class::REQUIRED_SOURCES.each_with_index do |source, index|
        next if source == "gnomad_lof_curation"
        ReferenceEvidenceRecord.create!(source: source, record_key: "seed-#{index}", gene_symbol: "RERE",
                                        disease_id: "MONDO:0000001", phenotype_id: "HP:0000001")
      end
      # The real row, as recorded from gnomAD's curation results.
      ReferenceEvidenceRecord.create!(
        source: "gnomad_lof_curation", record_key: "rere-1", gene_symbol: "RERE",
        gene_id: "ENSG00000142599", classification: "Not LoF",
        payload: { "Variant ID" => "1-8355104-CTTCT-C", "Verdict" => "Not LoF",
                   "Flag Last Exon" => "TRUE", "Flag Splice Rescue" => "FALSE",
                   "Flag Mapping Error" => "FALSE" }
      )
    end

    it "attaches the verdict and the raised flags to the curated allele" do
      curated = plant(pos: 8_355_104, ref: "CTTCT", alt: "C")

      described_class.new(run).annotate!
      payload = payload_for(curated)

      expect(payload["gnomad_lof_curation_verdict"]).to eq("Not LoF")
      expect(payload["gnomad_lof_curation_flags"]).to eq([ "Last Exon" ])
    end

    # The fix, stated as a test: another truncating variant in the same gene must
    # not inherit a verdict that was never about it.
    it "leaves a different variant in the same gene untouched" do
      curated = plant(pos: 8_355_104, ref: "CTTCT", alt: "C")
      neighbour = plant(pos: 8_400_000, ref: "G", alt: "A")

      described_class.new(run).annotate!

      expect(payload_for(curated)).to have_key("gnomad_lof_curation_verdict")
      expect(payload_for(neighbour)).not_to have_key("gnomad_lof_curation_verdict")
      # ...while the gene-level summary still reaches both.
      expect(payload_for(neighbour)).to have_key("gene_evidence")
    end

    it "does not surface the flags that were not raised" do
      curated = plant(pos: 8_355_104, ref: "CTTCT", alt: "C")

      described_class.new(run).annotate!

      expect(payload_for(curated)["gnomad_lof_curation_flags"])
        .not_to include("Splice Rescue", "Mapping Error")
    end
  end

  describe "building each gene's summary once" do
    let(:run) do
      job = Job.create!(job_type: :vcf_file, status: :running)
      AnalysisRun.create!(
        job: job, assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
        annotation_provider: AnalysisRun::PROVIDER_NATIVE, study_design: AnalysisRun::SINGLETON
      )
    end
    let(:annotator) do
      described_class.new(run, vcf_path: Rails.root.join("spec/fixtures/variants/hg002_slice.vcf"))
    end

    def plant_allele(pos:, gene_symbol:)
      hash = Allele.canonical_hash(
        assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
        chromosome_accession: "NC_000001.11", pos: pos, ref: "A", alt: "G"
      )
      allele = Allele.create!(
        assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
        chromosome_accession: "NC_000001.11", chrom_label: "chr1", pos: pos,
        end_pos: pos, ref: "A", alt: "G", variant_class: Allele::SNV, allele_hash: hash
      )
      RunVariant.create!(analysis_run: run, allele: allele, first_pass_ordinal: 1)
      AlleleAnnotationWriter.new(run).merge!(allele.id => { "gene_symbol" => gene_symbol })
      allele
    end

    def seed_evidence!(symbol)
      described_class::DIRECT_SOURCES.each_with_index do |source, index|
        ReferenceEvidenceRecord.create!(
          source: source, record_key: "#{symbol}-#{source}-#{index}", gene_symbol: symbol,
          disease_id: "MONDO:0000001", phenotype_id: "HP:0000001",
          classification: "supportive", payload: {}
        )
      end
    end

    before do
      run.analysis_passes.create!(
        filter_set: FilterSet.create!(name: "memo", version: 1, definition: { "all" => [] }),
        ordinal: 1, variant_count: 1, new_variant_count: 1
      )
      ReferenceTerm.find_or_create_by!(ontology: "HP", term_id: "HP:0000001") { |t| t.name = "P" }
      ReferenceTerm.find_or_create_by!(ontology: "MONDO", term_id: "MONDO:0000001") { |t| t.name = "D" }
      ReferenceEvidenceRecord.find_or_create_by!(
        source: "hpo_disease_phenotype", record_key: "dp-1"
      ) { |r| r.disease_id = "MONDO:0000001"; r.phenotype_id = "HP:0000001" }
      # Required but not summarised per gene: it is a per-variant verdict, and these
      # tests are about the gene summary cache. Present so preflight passes; matching
      # no allele here, which is what leaves the cache behaviour on its own.
      ReferenceEvidenceRecord.find_or_create_by!(
        source: "gnomad_lof_curation", record_key: "lof-none"
      ) { |r| r.payload = { "Variant ID" => "1-999999999-A-G", "Verdict" => "Not LoF" } }
      %w[GENEA GENEB GENEC GENED].each { |g| seed_evidence!(g) }
    end

    it "summarises a gene once however many alleles carry it" do
      allow(annotator).to receive(:compact_summary).and_call_original
      12.times { |i| plant_allele(pos: 100 + i, gene_symbol: "GENEA") }

      annotator.annotate!

      expect(annotator).to have_received(:compact_summary).once
    end

    it "does not re-summarise a gene seen in an earlier batch" do
      stub_const("#{described_class}::EVIDENCE_BATCH_SIZE", 2)
      6.times { |i| plant_allele(pos: 200 + i, gene_symbol: "GENEA") }
      allow(annotator).to receive(:compact_summary).and_call_original

      annotator.annotate!

      # Three batches of two over one gene: still one summary.
      expect(annotator).to have_received(:compact_summary).once
    end

    it "still writes the payload to every allele in the gene" do
      ids = 5.times.map { |i| plant_allele(pos: 300 + i, gene_symbol: "GENEA").id }

      annotator.annotate!

      written = AlleleAnnotation.where(allele_id: ids, analysis_run_id: run.id)
      expect(written.count).to eq(5)
      expect(written.filter_map { |a| a.payload["gene_evidence"] }.uniq.size).to eq(1)
      expect(written.first.payload["gene_evidence"]).to be_present
    end

    it "summarises each distinct gene separately" do
      allow(annotator).to receive(:compact_summary).and_call_original
      %w[GENEA GENEB GENEC].each_with_index { |g, i| plant_allele(pos: 400 + i, gene_symbol: g) }

      annotator.annotate!

      expect(annotator).to have_received(:compact_summary).exactly(3).times
    end

    # A gene with no curated evidence is worth remembering too, or a long
    # uncurated gene re-queries the knowledge base once per allele in it.
    it "remembers that a gene has no evidence" do
      stub_const("#{described_class}::EVIDENCE_BATCH_SIZE", 1)
      allow(ReferenceEvidenceRecord).to receive(:for_genes).and_call_original
      4.times { |i| plant_allele(pos: 500 + i, gene_symbol: "NOTAREALGENE") }

      annotator.annotate!

      expect(ReferenceEvidenceRecord).to have_received(:for_genes).once
    end

    # Invented OMIM content: the real file is licensed and never committed.
    describe "with OMIM loaded" do
      def omim!(symbol, mim, name, status, inheritance: nil)
        ReferenceEvidenceRecord.create!(
          source: "omim", record_key: "omim-#{symbol}-#{mim}", gene_symbol: symbol,
          disease_id: "OMIM:#{mim}", classification: status, inheritance: inheritance,
          payload: { "gene_mim" => "99#{mim.last(4)}", "phenotype_mim" => mim, "phenotype" => name,
                     "mapping_key" => 3, "inheritance" => Array(inheritance) }
        )
      end

      def plant_cnv(pos:, genes:)
        hash = Allele.canonical_hash(
          assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
          chromosome_accession: "NC_000001.11", pos: pos, ref: "N", alt: "<DEL>"
        )
        allele = Allele.create!(
          assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
          chromosome_accession: "NC_000001.11", chrom_label: "chr1", pos: pos,
          end_pos: pos + 50_000, ref: "N", alt: "<DEL>", variant_class: Allele::DEL, allele_hash: hash
        )
        RunVariant.create!(analysis_run: run, allele: allele, first_pass_ordinal: 1)
        AlleleAnnotationWriter.new(run).merge!(allele.id => { "cnv_gene_symbols" => genes.join(";") })
        allele
      end

      before do
        omim!("GENEA", "999101", "Disorder A", "molecular basis known", inheritance: "Autosomal recessive")
        omim!("GENEA", "999102", "Possible disorder A2", "provisional")
        omim!("GENEC", "999103", "Disorder C", "molecular basis known", inheritance: "Autosomal dominant")
      end

      def payload_of(allele)
        AlleleAnnotation.find_by!(analysis_run_id: run.id, allele_id: allele.id).payload
      end

      it "adds OMIM to the gene summary, the disease union and the inheritance" do
        allele = plant_allele(pos: 700, gene_symbol: "GENEA")

        receipt = annotator.annotate!
        payload = payload_of(allele)

        expect(payload["omim_phenotypes"]).to contain_exactly(
          include("gene" => "GENEA", "id" => "OMIM:999101", "name" => "Disorder A",
                  "status" => "molecular basis known", "inheritance" => [ "Autosomal recessive" ]),
          include("id" => "OMIM:999102", "status" => "provisional")
        )
        expect(payload["disease_ids"]).to include("OMIM:999101", "OMIM:999102")
        # What AcmgEvidence#gene_modes reads: only the confirmed link's mode.
        expect(payload.dig("gene_evidence", "omim", "inheritance")).to eq([ "Autosomal recessive" ])
        expect(run.reload.available_fields).to include("omim_phenotypes")
        expect(receipt["omim"]).to eq("loaded")
        expect(receipt.dig("sources", "omim")).to eq(3)
      end

      # A deletion has no gene_symbol and no gene summary, but OMIM's phenotypes
      # for every gene it spans are TCAG's OMIM_Morbid question.
      it "lists the OMIM phenotypes of every gene a copy-number call spans" do
        cnv = plant_cnv(pos: 800, genes: %w[GENEB GENEC GENEA])

        annotator.annotate!
        payload = payload_of(cnv)

        expect(payload["omim_phenotypes"].map { |entry| [ entry["gene"], entry["id"] ] }).to eq(
          [ [ "GENEC", "OMIM:999103" ], [ "GENEA", "OMIM:999101" ], [ "GENEA", "OMIM:999102" ] ]
        )
        expect(payload).not_to have_key("gene_evidence")
      end

      it "caps a large call's list" do
        stub_const("#{described_class}::OMIM_PHENOTYPE_LIMIT", 2)
        cnv = plant_cnv(pos: 900, genes: %w[GENEA GENEC])

        annotator.annotate!

        expect(payload_of(cnv)["omim_phenotypes"].size).to eq(2)
      end
    end

    it "keeps the cache bounded" do
      stub_const("#{described_class}::SUMMARY_CACHE_LIMIT", 2)
      stub_const("#{described_class}::EVIDENCE_BATCH_SIZE", 1)
      %w[GENEA GENEB GENEC GENED].each_with_index { |g, i| plant_allele(pos: 600 + i, gene_symbol: g) }

      annotator.annotate!

      expect(annotator.instance_variable_get(:@summaries).size).to be <= 2
    end
  end
end
