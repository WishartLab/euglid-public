require "rails_helper"

# The three read-time narrowings. Each of them reads evidence the pipeline already
# computed and previously had no way to reach: a keyword over the annotation, a
# gene panel that used to require authoring a FilterSet and re-running the passes,
# and the patient's own phenotype, which was written by its own stage and shown to
# nobody.
RSpec.describe CandidateFilter do
  let(:job) { Job.create!(job_type: :vcf_file, status: :completed) }
  let(:fields) do
    %w[gene_symbol cnv_gene_symbols clinvar_gene_symbol clinvar_conditions
       hpo_terms mondo_terms acmg_criteria phenotype_match]
  end
  let(:run) do
    AnalysisRun.create!(
      job: job, assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
      annotation_provider: AnalysisRun::PROVIDER_NATIVE, study_design: AnalysisRun::TRIO,
      available_fields: fields
    )
  end

  def plant(pos:, payload: {}, source_key: AlleleAnnotation::NATIVE_SOURCE)
    hash = Allele.canonical_hash(assembly_accession: run.assembly_accession,
      chromosome_accession: "NC_000001.11", pos: pos, ref: "A", alt: "G")
    allele = Allele.create!(assembly_accession: run.assembly_accession,
      chromosome_accession: "NC_000001.11", chrom_label: "chr1", pos: pos, end_pos: pos,
      ref: "A", alt: "G", allele_hash: hash, variant_class: Allele::SNV)
    RunVariant.create!(analysis_run: run, allele: allele, first_pass_ordinal: 1,
                       first_pass_template: FilterTemplates::DEFAULT)
    AlleleAnnotation.create!(allele: allele, analysis_run: run,
                             source_key: source_key, payload: payload)
    allele
  end

  def candidates = run.run_variants.surfaced

  describe ".search" do
    it "does nothing below the minimum query length, rather than matching everything" do
      plant(pos: 100, payload: { "gene_symbol" => "SCN2A" })
      result = described_class.search(candidates, run, "S")

      expect(result.applied).to be(false)
      expect(result.scope.count).to eq(1)
    end

    it "matches a gene symbol" do
      scn2a = plant(pos: 100, payload: { "gene_symbol" => "SCN2A" })
      plant(pos: 200, payload: { "gene_symbol" => "TTN" })

      expect(described_class.search(candidates, run, "SCN2A").scope.pluck(:allele_id)).to eq([ scn2a.id ])
    end

    it "ignores case, so a gene typed in lower case still finds it" do
      scn2a = plant(pos: 100, payload: { "gene_symbol" => "SCN2A" })

      expect(described_class.search(candidates, run, "scn2a").scope.pluck(:allele_id)).to eq([ scn2a.id ])
    end

    # The array-of-objects case: `hpo_terms` is [{"id","name"}], and one text rule
    # over the rendered JSON has to reach the name inside it.
    it "matches a phenotype term by name inside a nested array" do
      gene = plant(pos: 100, payload: {
        "gene_symbol" => "KCNQ2",
        "hpo_terms" => [ { "id" => "HP:0011097", "name" => "Epileptic spasms" } ]
      })
      plant(pos: 200, payload: { "gene_symbol" => "TTN" })

      expect(described_class.search(candidates, run, "epilep").scope.pluck(:allele_id)).to eq([ gene.id ])
    end

    # The array-of-strings case, and the query a reviewer most obviously types.
    it "matches an ACMG code" do
      pvs1 = plant(pos: 100, payload: { "acmg_criteria" => %w[PVS1 PM2] })
      plant(pos: 200, payload: { "acmg_criteria" => %w[BA1] })

      expect(described_class.search(candidates, run, "PVS1").scope.pluck(:allele_id)).to eq([ pvs1.id ])
    end

    it "matches a ClinVar condition" do
      hit = plant(pos: 100, payload: { "clinvar_conditions" => [ "Nemaline myopathy 7" ] })
      plant(pos: 200, payload: { "clinvar_conditions" => [ "Long QT syndrome" ] })

      expect(described_class.search(candidates, run, "nemaline").scope.pluck(:allele_id)).to eq([ hit.id ])
    end

    # A TCAG table's gene_symbol lands under the profile's key while its ClinVar
    # and ACMG evidence lands under the native one. A reviewer searching a gene
    # should not have to know which producer filled the tables.
    it "reaches a payload written under an annotated table's own source key" do
      profile = plant(pos: 100, payload: { "gene_symbol" => "SCN2A" }, source_key: "tcag_annovar")

      expect(described_class.search(candidates, run, "SCN2A").scope.pluck(:allele_id)).to eq([ profile.id ])
    end

    it "escapes LIKE metacharacters so a wildcard is a literal" do
      plant(pos: 100, payload: { "gene_symbol" => "SCN2A" })

      expect(described_class.search(candidates, run, "%").scope.count).to eq(0)
      expect(described_class.search(candidates, run, "S_N2A").scope.count).to eq(0)
    end

    # The contract this whole class exists to hold. A run whose gene evidence was
    # never loaded cannot answer a keyword question, and an empty list is
    # indistinguishable from "nothing matched" unless the answer says so.
    it "reports the fields it could not consult rather than returning a bare empty list" do
      run.update!(available_fields: %w[gene_symbol])
      plant(pos: 100, payload: { "gene_symbol" => "SCN2A" })

      result = described_class.search(candidates, run, "epilep")
      expect(result.evaluable?).to be(false)
      expect(result.unavailable).to include("field:hpo_terms", "field:acmg_criteria")
      # ...and it still searched the one field the run does carry.
      expect(described_class.search(candidates, run, "SCN2A").scope.count).to eq(1)
    end

    it "refuses entirely when the run carries no searchable field at all" do
      run.update!(available_fields: %w[qual filter_status])
      plant(pos: 100, payload: { "gene_symbol" => "SCN2A" })

      result = described_class.search(candidates, run, "SCN2A")
      expect(result.scope.count).to eq(0)
      expect(result.unavailable).to include("field:gene_symbol")
    end

    describe "a locus query" do
      it "takes a position rather than matching its digits against gene names" do
        at = plant(pos: 948_921, payload: { "gene_symbol" => "ISG15" })
        plant(pos: 100, payload: { "gene_symbol" => "948921-like" })

        expect(described_class.search(candidates, run, "chr1:948921").scope.pluck(:allele_id)).to eq([ at.id ])
      end

      it "accepts a range, a bare contig, commas, and the unprefixed form" do
        low = plant(pos: 1_000)
        high = plant(pos: 5_000)

        expect(described_class.search(candidates, run, "chr1:900-1,100").scope.pluck(:allele_id)).to eq([ low.id ])
        expect(described_class.search(candidates, run, "1").scope.pluck(:allele_id))
          .to match_array([ low.id, high.id ])
      end

      it "answers empty for a contig this assembly does not have" do
        plant(pos: 100)

        expect(described_class.search(candidates, run, "chr99:100").scope.count).to eq(0)
      end
    end
  end

  describe ".gene_panel" do
    let!(:panel) do
      GenePanel.create!(slug: "epilepsy", name: "Epilepsy", source: GenePanel::SOURCE_MANUAL,
                        gene_count: 2, built_at: Time.current).tap do |p|
        p.gene_panel_members.create!(gene_symbol: "SCN2A")
        p.gene_panel_members.create!(gene_symbol: "KCNQ2")
      end
    end

    it "narrows to candidates in the panel" do
      inside = plant(pos: 100, payload: { "gene_symbol" => "SCN2A" })
      plant(pos: 200, payload: { "gene_symbol" => "TTN" })

      expect(described_class.gene_panel(candidates, run, "epilepsy").scope.pluck(:allele_id))
        .to eq([ inside.id ])
    end

    # A CNV has no `gene_symbol` — the consequence engine skips symbolic ALTs — so
    # a panel reading only that key excludes every copy-number call silently,
    # which looks exactly like "no CNV hit the panel".
    it "reads a copy-number call's overlapped genes too" do
      cnv = plant(pos: 100, payload: { "cnv_gene_symbols" => "FOO;KCNQ2;BAR" })

      expect(described_class.gene_panel(candidates, run, "epilepsy").scope.pluck(:allele_id))
        .to eq([ cnv.id ])
    end

    # Nor does an inversion, and the structural source reads only copy-number
    # changes: its genes are AnnotSV's, under their own key.
    it "reads the genes AnnotSV put an insertion, inversion or breakend in" do
      inversion = plant(pos: 100, payload: { "annotsv_sv_type" => "INV", "sv_gene_symbols" => "FOO;KCNQ2" })

      expect(described_class.gene_panel(candidates, run, "epilepsy").scope.pluck(:allele_id))
        .to eq([ inversion.id ])
    end

    # The two halves of availability, both reported by name. A panel nobody built
    # must not compile to a predicate that matches nothing.
    it "names an unbuilt panel rather than answering zero" do
      plant(pos: 100, payload: { "gene_symbol" => "SCN2A" })

      result = described_class.gene_panel(candidates, run, "no_such_panel")
      expect(result.evaluable?).to be(false)
      expect(result.unavailable).to eq([ "gene_panel:no_such_panel" ])
    end

    it "names a missing gene symbol field" do
      run.update!(available_fields: %w[qual])
      result = described_class.gene_panel(candidates, run, "epilepsy")

      expect(result.unavailable).to include("field:gene_symbol")
    end

    it "unions several panels and does nothing when none are named" do
      plant(pos: 100, payload: { "gene_symbol" => "SCN2A" })
      expect(described_class.gene_panel(candidates, run, "").applied).to be(false)
      expect(described_class.gene_panel(candidates, run, "epilepsy,epilepsy").scope.count).to eq(1)
    end
  end

  describe ".phenotype" do
    # The three states, and why the middle one cannot be folded into the last.
    # PhenotypeMatch writes an object on a hit, an explicit null for a gene it
    # checked and did not match, and nothing at all where no phenotype was
    # recorded. Reporting "nobody asked" as "does not fit" turns a gap into
    # evidence.
    it "separates matched, checked-and-unmatched, and never-checked" do
      matched = plant(pos: 100, payload: { "phenotype_match" => { "terms" => [ "HP:0001250" ] } })
      unmatched = plant(pos: 200, payload: { "phenotype_match" => nil })
      plant(pos: 300, payload: { "gene_symbol" => "TTN" })   # never checked

      expect(described_class.phenotype(candidates, run, "matched").scope.pluck(:allele_id))
        .to eq([ matched.id ])
      expect(described_class.phenotype(candidates, run, "unmatched").scope.pluck(:allele_id))
        .to eq([ unmatched.id ])
    end

    it "does nothing for an unrecognised state" do
      plant(pos: 100, payload: { "phenotype_match" => nil })

      expect(described_class.phenotype(candidates, run, "").applied).to be(false)
      expect(described_class.phenotype(candidates, run, "maybe").scope.count).to eq(1)
    end

    it "reports the field rather than answering zero where the stage never ran" do
      run.update!(available_fields: %w[gene_symbol])
      plant(pos: 100, payload: { "gene_symbol" => "SCN2A" })

      result = described_class.phenotype(candidates, run, "matched")
      expect(result.evaluable?).to be(false)
      expect(result.unavailable).to eq([ "field:phenotype_match" ])
    end
  end

  # Each narrowing is a separate EXISTS, so a run holding two annotation rows per
  # allele — the enrichment stages' native key and an annotated table's profile
  # key — cannot double a row and inflate the paged total.
  it "does not fan out a row that carries two annotation sources" do
    allele = plant(pos: 100, payload: { "gene_symbol" => "SCN2A" })
    AlleleAnnotation.create!(allele: allele, analysis_run: run, source_key: "tcag_annovar",
                             payload: { "gene_symbol" => "SCN2A" })

    expect(described_class.search(candidates, run, "SCN2A").scope.count).to eq(1)
  end
end
