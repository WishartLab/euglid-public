require "rails_helper"

# The reason this class exists is that each half of a compound het looks like an
# ordinary rare het to every per-variant predicate the cascade runs. The reason
# it is hard is that two rare hets in one gene are on opposite copies only about
# half the time, and a cis pair leaves one intact copy and explains nothing.
#
# So the tests that matter are the ones separating trans from cis, and each of
# the three routes from the others.
RSpec.describe CompoundHetDeriver do
  let(:run) do
    job = Job.create!(job_type: :vcf_file, status: :running)
    AnalysisRun.create!(
      job: job, assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
      annotation_provider: AnalysisRun::PROVIDER_NATIVE, study_design: AnalysisRun::TRIO,
      joint_called: false, available_fields: %w[gene_symbol gnomad_exome_all]
    )
  end
  let!(:proband) { run.samples.create!(name: "P", ordinal: 0, pedigree_role: Sample::PROBAND) }
  let!(:mother)  { run.samples.create!(name: "M", ordinal: 1, pedigree_role: Sample::MOTHER) }
  let!(:father)  { run.samples.create!(name: "F", ordinal: 2, pedigree_role: Sample::FATHER) }

  # One proband het at `pos` in `gene`, with whatever phasing/inheritance the
  # case under test needs.
  def plant(pos:, gene:, inheritance: nil, phase_set: nil, genotype: "0/1",
            af: nil, zygosity: VariantCall::HET, typeseq: nil)
    hash = Allele.canonical_hash(assembly_accession: run.assembly_accession,
      chromosome_accession: "NC_000001.11", pos: pos, ref: "A", alt: "G")
    allele = Allele.create!(assembly_accession: run.assembly_accession,
      chromosome_accession: "NC_000001.11", chrom_label: "chr1", pos: pos, end_pos: pos,
      ref: "A", alt: "G", allele_hash: hash, variant_class: Allele::SNV)
    rv = RunVariant.create!(analysis_run: run, allele: allele, inheritance: inheritance)
    VariantCall.create!(analysis_run: run, sample: proband, allele: allele,
                        zygosity: zygosity, genotype: genotype,
                        phased: genotype.include?("|"), phase_set: phase_set)
    payload = { "gene_symbol" => gene }
    payload["gnomad_exome_all"] = af unless af.nil?
    payload["typeseq"] = typeseq unless typeseq.nil?
    AlleleAnnotation.create!(allele: allele, analysis_run: run,
      source_key: AlleleAnnotation::NATIVE_SOURCE,
      match_method: AlleleAnnotation::MATCH_INGEST, payload: payload)
    rv
  end

  def derive(**opts) = described_class.new(run, **opts).derive!
  def status_at(rv) = rv.reload.comp_het_status
  def group_at(rv)  = rv.reload.comp_het_group

  describe "trans_confirmed — one from each parent" do
    it "pairs a maternal and a paternal variant in one gene" do
      a = plant(pos: 100, gene: "ATP13A2", inheritance: RunVariant::MATERNAL)
      b = plant(pos: 200, gene: "ATP13A2", inheritance: RunVariant::PATERNAL)

      expect(derive).to eq({ described_class::TRANS_CONFIRMED => 2 })
      expect(status_at(a)).to eq(RunVariant::COMP_HET_TRANS_CONFIRMED)
      expect(group_at(b)).to eq("ATP13A2")
    end

    # The cis case, and the one a naive implementation gets wrong. Two variants
    # both from the mother are on the SAME copy; the paternal copy is intact and
    # this is not a recessive explanation for anything.
    it "does not call trans when both came from the same parent" do
      plant(pos: 100, gene: "ATP13A2", inheritance: RunVariant::MATERNAL)
      plant(pos: 200, gene: "ATP13A2", inheritance: RunVariant::MATERNAL)

      expect(derive).to eq({ described_class::UNPHASED => 2 })
    end

    # InheritanceDeriver only pins a parent when the other is a confident
    # hom-ref. "inherited" means it came from a parent but which one is unknown,
    # which cannot establish trans.
    it "does not call trans from an unpinned inherited label" do
      plant(pos: 100, gene: "ATP13A2", inheritance: RunVariant::MATERNAL)
      plant(pos: 200, gene: "ATP13A2", inheritance: RunVariant::INHERITED)

      expect(derive).to eq({ described_class::UNPHASED => 2 })
    end
  end

  describe "trans_phased — read-backed, no pedigree needed" do
    it "pairs opposite haplotypes within one phase set" do
      a = plant(pos: 100, gene: "HSPG2", phase_set: "12345", genotype: "0|1")
      plant(pos: 200, gene: "HSPG2", phase_set: "12345", genotype: "1|0")

      expect(derive).to eq({ described_class::TRANS_PHASED => 2 })
      expect(status_at(a)).to eq(RunVariant::COMP_HET_TRANS_PHASED)
    end

    # Same haplotype = cis. Both variants sit on one copy.
    it "does not call trans for two variants on the same haplotype" do
      plant(pos: 100, gene: "HSPG2", phase_set: "12345", genotype: "0|1")
      plant(pos: 200, gene: "HSPG2", phase_set: "12345", genotype: "0|1")

      expect(derive).to eq({ described_class::UNPHASED => 2 })
    end

    # A phase set only relates variants inside it. Two different phase sets say
    # nothing about each other, however the haplotype bits happen to read.
    it "does not compare across phase sets" do
      plant(pos: 100, gene: "HSPG2", phase_set: "12345", genotype: "0|1")
      plant(pos: 200, gene: "HSPG2", phase_set: "99999", genotype: "1|0")

      expect(derive).to eq({ described_class::UNPHASED => 2 })
    end

    it "ignores an unphased genotype even inside a phase set" do
      plant(pos: 100, gene: "HSPG2", phase_set: "12345", genotype: "0/1")
      plant(pos: 200, gene: "HSPG2", phase_set: "12345", genotype: "1|0")

      expect(derive).to eq({ described_class::UNPHASED => 2 })
    end

    it "works with no parents at all" do
      run.update!(study_design: AnalysisRun::SINGLETON)
      mother.destroy!
      father.destroy!
      plant(pos: 100, gene: "HSPG2", phase_set: "7", genotype: "0|1")
      plant(pos: 200, gene: "HSPG2", phase_set: "7", genotype: "1|0")

      expect(derive).to eq({ described_class::TRANS_PHASED => 2 })
    end
  end

  describe "scoping" do
    it "needs two variants in the same gene" do
      plant(pos: 100, gene: "ATP13A2", inheritance: RunVariant::MATERNAL)
      plant(pos: 200, gene: "PLEKHG5", inheritance: RunVariant::PATERNAL)

      expect(derive).to eq({})
    end

    # Pairing every het in a gene is useless — a typical gene carries dozens of
    # common ones and every pair would combine. The ceiling is what makes the
    # output a shortlist.
    it "ignores variants above the frequency ceiling" do
      plant(pos: 100, gene: "TTN", inheritance: RunVariant::MATERNAL, af: 0.3)
      plant(pos: 200, gene: "TTN", inheritance: RunVariant::PATERNAL, af: 0.4)

      expect(derive).to eq({})
      expect(derive(max_af: 0.5)).to eq({ described_class::TRANS_CONFIRMED => 2 })
    end

    it "keeps a variant absent from gnomAD, which is the rarest case of all" do
      plant(pos: 100, gene: "ATP13A2", inheritance: RunVariant::MATERNAL)
      plant(pos: 200, gene: "ATP13A2", inheritance: RunVariant::PATERNAL, af: 0.0001)

      expect(derive).to eq({ described_class::TRANS_CONFIRMED => 2 })
    end

    # A homozygote is already biallelic on its own — InheritanceDeriver labels it
    # hom_recessive and it is not half of a compound pair.
    it "considers only heterozygous proband calls" do
      plant(pos: 100, gene: "ATP13A2", inheritance: RunVariant::MATERNAL)
      plant(pos: 200, gene: "ATP13A2", zygosity: VariantCall::HOM_ALT, genotype: "1/1")

      expect(derive).to eq({})
    end

    it "skips a variant with no gene" do
      plant(pos: 100, gene: "ATP13A2", inheritance: RunVariant::MATERNAL)
      a = plant(pos: 200, gene: "ATP13A2", inheritance: RunVariant::PATERNAL)
      AlleleAnnotation.find_by!(allele_id: a.allele_id).update!(payload: {})

      expect(derive).to eq({})
    end
  end

  describe "re-running" do
    it "clears labels that no longer qualify" do
      a = plant(pos: 100, gene: "ATP13A2", inheritance: RunVariant::MATERNAL)
      b = plant(pos: 200, gene: "ATP13A2", inheritance: RunVariant::PATERNAL)
      derive
      expect(status_at(a)).to be_present

      # Tighten the ceiling below what these carry, so nothing qualifies.
      AlleleAnnotation.where(analysis_run: run).find_each do |ann|
        ann.update!(payload: ann.payload.merge("gnomad_exome_all" => 0.5))
      end

      expect(derive).to eq({})
      expect(status_at(a)).to be_nil
      expect(group_at(b)).to be_nil
    end
  end

  describe "the strongest route wins" do
    it "prefers a confirmed parental pair over an unphased third variant" do
      plant(pos: 100, gene: "ATP13A2", inheritance: RunVariant::MATERNAL)
      plant(pos: 200, gene: "ATP13A2", inheritance: RunVariant::PATERNAL)
      plant(pos: 300, gene: "ATP13A2")

      expect(derive).to eq({ described_class::TRANS_CONFIRMED => 3 })
    end
  end

  it "is filterable once derived" do
    plant(pos: 100, gene: "ATP13A2", inheritance: RunVariant::MATERNAL)
    plant(pos: 200, gene: "ATP13A2", inheritance: RunVariant::PATERNAL)
    plant(pos: 300, gene: "HSPG2", phase_set: "7", genotype: "0|1")
    plant(pos: 400, gene: "HSPG2", phase_set: "7", genotype: "0|1")
    derive

    result = FilterSetEvaluator.new(run, {
      "field" => "comp_het_status", "op" => "in",
      "value" => RunVariant::COMP_HET_TRANS
    }).evaluate

    expect(result).to be_evaluable
    expect(result.count).to eq(2)
  end

  # A het deletion of one copy plus a het SNV on the other is a compound het, and
  # it is the pairing CNV analysis exists to find. It was invisible here: the
  # consequence engine skips symbolic ALTs, so a CNV carries no `gene_symbol` and
  # the query that groups on one could never see it.
  describe "a copy-number call as the second hit" do
    def plant_cnv(pos:, genes:, inheritance: nil, span: 100_000, af: nil,
                  genotype: "0/1", phase_set: nil)
      hash = Allele.canonical_hash(assembly_accession: run.assembly_accession,
        chromosome_accession: "NC_000001.11", pos: pos, ref: "N", alt: "<DEL>")
      allele = Allele.create!(assembly_accession: run.assembly_accession,
        chromosome_accession: "NC_000001.11", chrom_label: "chr1", pos: pos,
        end_pos: pos + span - 1, ref: "N", alt: "<DEL>",
        allele_hash: hash, variant_class: Allele::DEL)
      rv = RunVariant.create!(analysis_run: run, allele: allele, inheritance: inheritance)
      VariantCall.create!(analysis_run: run, sample: proband, allele: allele,
                          zygosity: VariantCall::HET, genotype: genotype,
                          phased: genotype.include?("|"), phase_set: phase_set)
      payload = { "cnv_kind" => "loss", "cnv_gene_symbols" => genes.join(";") }
      payload["cnv_population_frequency"] = af unless af.nil?
      AlleleAnnotation.create!(allele: allele, analysis_run: run,
        source_key: AlleleAnnotation::NATIVE_SOURCE,
        match_method: AlleleAnnotation::MATCH_RECIPROCAL_OVERLAP, payload: payload)
      rv
    end

    it "pairs a deletion with a sequence variant in a gene it covers" do
      cnv = plant_cnv(pos: 900_001, genes: %w[FOO ATP13A2 BAR],
                      inheritance: RunVariant::MATERNAL)
      snv = plant(pos: 950_000, gene: "ATP13A2", inheritance: RunVariant::PATERNAL)

      expect(derive).to eq({ described_class::TRANS_CONFIRMED => 2 })
      expect(group_at(cnv)).to eq("ATP13A2")
      expect(status_at(snv)).to eq(RunVariant::COMP_HET_TRANS_CONFIRMED)
    end

    it "does not pair it with a variant in a gene it does not cover" do
      plant_cnv(pos: 900_001, genes: %w[FOO BAR], inheritance: RunVariant::MATERNAL)
      plant(pos: 950_000, gene: "ATP13A2", inheritance: RunVariant::PATERNAL)

      expect(derive).to be_empty
    end

    it "pairs two deletions overlapping the same gene" do
      plant_cnv(pos: 900_001, genes: %w[ATP13A2], inheritance: RunVariant::MATERNAL)
      plant_cnv(pos: 800_001, genes: %w[ATP13A2], inheritance: RunVariant::PATERNAL)

      expect(derive).to eq({ described_class::TRANS_CONFIRMED => 2 })
    end

    # A CNV has neither gnomAD key, so both COALESCE to zero and it clears a
    # ceiling it was never measured against. Without a test on its own frequency,
    # every common polymorphic deletion pairs with every rare SNV under it.
    it "does not pair a deletion that is common in healthy cohorts" do
      plant_cnv(pos: 900_001, genes: %w[ATP13A2], af: 0.15,
                inheritance: RunVariant::MATERNAL)
      plant(pos: 950_000, gene: "ATP13A2", inheritance: RunVariant::PATERNAL)

      expect(derive).to be_empty
    end

    it "still pairs a rare one" do
      plant_cnv(pos: 900_001, genes: %w[ATP13A2], af: 0.0001,
                inheritance: RunVariant::MATERNAL)
      plant(pos: 950_000, gene: "ATP13A2", inheritance: RunVariant::PATERNAL)

      expect(derive).to eq({ described_class::TRANS_CONFIRMED => 2 })
    end

    # comp_het_group is one column and a CNV belongs to a group for every gene
    # under it. One has to win, and it should be the best-evidenced rather than
    # whichever the hash stamped last.
    describe "a deletion that lands in more than one gene's group" do
      it "keeps the group with the strongest evidence" do
        cnv = plant_cnv(pos: 900_001, genes: %w[AAA ZZZ], inheritance: RunVariant::MATERNAL)
        # AAA sorts first but can only reach unphased; ZZZ reaches trans_confirmed.
        plant(pos: 910_000, gene: "AAA", inheritance: RunVariant::MATERNAL)
        plant(pos: 920_000, gene: "ZZZ", inheritance: RunVariant::PATERNAL)

        derive

        expect(group_at(cnv)).to eq("ZZZ")
        expect(status_at(cnv)).to eq(RunVariant::COMP_HET_TRANS_CONFIRMED)
      end

      # The guarantee is order-independence, so the test has to supply the hostile
      # order rather than hope the database does not. Asserting against whatever
      # Postgres happens to return proves nothing: with no ORDER BY, the row order
      # IS the thing under test, and a version with no tie-break passes whenever
      # the rows arrive already in the right order.
      [ %w[AAA BBB], %w[BBB AAA] ].each do |arrival|
        it "picks the same group whether the rows arrive #{arrival.join(' then ')}" do
          cnv = plant_cnv(pos: 900_001, genes: %w[AAA BBB], inheritance: RunVariant::MATERNAL)
          plant(pos: 910_000, gene: "AAA", inheritance: RunVariant::MATERNAL)
          plant(pos: 920_000, gene: "BBB", inheritance: RunVariant::MATERNAL)

          deriver = described_class.new(run)
          allow(deriver).to receive(:candidates_for).and_wrap_original do |original, *args|
            original.call(*args)
                    .sort_by { |c| [ arrival.index(c.gene) || arrival.size, c.run_variant_id ] }
          end
          deriver.derive!

          expect(group_at(cnv)).to eq("AAA")
        end
      end

      # The tally used to be incremented per group, so a variant stamped into two
      # groups and then overwritten was counted twice and the numbers exceeded the
      # number of variants that exist.
      it "counts each variant once, whatever it was stamped into" do
        plant_cnv(pos: 900_001, genes: %w[AAA BBB], inheritance: RunVariant::MATERNAL)
        plant(pos: 910_000, gene: "AAA", inheritance: RunVariant::MATERNAL)
        plant(pos: 920_000, gene: "BBB", inheritance: RunVariant::MATERNAL)

        tally = derive

        expect(tally.values.sum).to eq(RunVariant.where(analysis_run_id: run.id)
                                                 .where.not(comp_het_status: nil).count)
      end
    end
  end

  # Sharing a gene symbol is not the same as being able to break the gene, and on
  # the first real run the difference was most of the output: 196 partners were
  # intergenic — where ANNOVAR names the *nearest* gene, not one the variant is
  # in — and intronic partners outnumbered coding ones 36 to 1.
  describe "what may serve as a partner" do
    let(:run) do
      job = Job.create!(job_type: :vcf_file, status: :running)
      AnalysisRun.create!(
        job: job, assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
        annotation_provider: AnalysisRun::PROVIDER_NATIVE, study_design: AnalysisRun::TRIO,
        joint_called: false,
        available_fields: %w[gene_symbol gnomad_exome_all typeseq]
      )
    end

    it "is applied when the run carries consequence annotation" do
      expect(described_class.new(run)).to be_restricted
    end

    %w[exonic splicing UTR3 UTR5 ncRNA_exonic].each do |consequence|
      it "pairs a #{consequence} variant" do
        plant(pos: 100, gene: "ATP13A2", typeseq: consequence,
              inheritance: RunVariant::MATERNAL)
        plant(pos: 200, gene: "ATP13A2", typeseq: "exonic",
              inheritance: RunVariant::PATERNAL)

        expect(derive).to eq({ described_class::TRANS_CONFIRMED => 2 })
      end
    end

    %w[intronic intergenic ncRNA_intronic upstream downstream].each do |consequence|
      it "does not pair a #{consequence} variant" do
        plant(pos: 100, gene: "ATP13A2", typeseq: consequence,
              inheritance: RunVariant::MATERNAL)
        plant(pos: 200, gene: "ATP13A2", typeseq: "exonic",
              inheritance: RunVariant::PATERNAL)

        expect(derive).to be_empty
      end
    end

    # ANNOVAR writes compound values. One qualifying component is enough, and
    # `upstream;downstream` must not qualify merely by having two of them.
    it "reads a compound consequence by its components" do
      plant(pos: 100, gene: "ATP13A2", typeseq: "exonic;splicing",
            inheritance: RunVariant::MATERNAL)
      plant(pos: 200, gene: "ATP13A2", typeseq: "UTR5;UTR3",
            inheritance: RunVariant::PATERNAL)

      expect(derive).to eq({ described_class::TRANS_CONFIRMED => 2 })
    end

    it "does not read upstream;downstream as qualifying" do
      plant(pos: 100, gene: "ATP13A2", typeseq: "upstream;downstream",
            inheritance: RunVariant::MATERNAL)
      plant(pos: 200, gene: "ATP13A2", typeseq: "exonic",
            inheritance: RunVariant::PATERNAL)

      expect(derive).to be_empty
    end

    # A copy-number call has no consequence annotation at all — the engine skips
    # symbolic ALTs — so the restriction must not silently exclude the very thing
    # the CNV track was built to pair.
    it "exempts a copy-number call, which carries no consequence" do
      hash = Allele.canonical_hash(assembly_accession: run.assembly_accession,
        chromosome_accession: "NC_000001.11", pos: 900_001, ref: "N", alt: "<DEL>")
      allele = Allele.create!(assembly_accession: run.assembly_accession,
        chromosome_accession: "NC_000001.11", chrom_label: "chr1", pos: 900_001,
        end_pos: 999_999, ref: "N", alt: "<DEL>", allele_hash: hash,
        variant_class: Allele::DEL)
      RunVariant.create!(analysis_run: run, allele: allele,
                         inheritance: RunVariant::MATERNAL)
      VariantCall.create!(analysis_run: run, sample: proband, allele: allele,
                          zygosity: VariantCall::HET, genotype: "0/1")
      AlleleAnnotation.create!(allele: allele, analysis_run: run,
        source_key: AlleleAnnotation::NATIVE_SOURCE,
        match_method: AlleleAnnotation::MATCH_RECIPROCAL_OVERLAP,
        payload: { "cnv_kind" => "loss", "cnv_gene_symbols" => "ATP13A2" })
      plant(pos: 950_000, gene: "ATP13A2", typeseq: "exonic",
            inheritance: RunVariant::PATERNAL)

      expect(derive).to eq({ described_class::TRANS_CONFIRMED => 2 })
    end

    it "can be turned off for a run whose consequence calls you distrust" do
      plant(pos: 100, gene: "ATP13A2", typeseq: "intronic",
            inheritance: RunVariant::MATERNAL)
      plant(pos: 200, gene: "ATP13A2", typeseq: "intronic",
            inheritance: RunVariant::PATERNAL)

      expect(derive(restrict_partners: false)).to eq({ described_class::TRANS_CONFIRMED => 2 })
    end
  end

  # The honest-unavailability case. A run nobody ran the consequence engine over
  # cannot be filtered on consequence, and returning nothing would read as "no
  # compound hets" when it means "nothing said which variants are in a gene".
  describe "a run with no consequence annotation" do
    it "falls back to pairing on the gene symbol and says so" do
      expect(described_class.new(run)).not_to be_restricted

      plant(pos: 100, gene: "ATP13A2", inheritance: RunVariant::MATERNAL)
      plant(pos: 200, gene: "ATP13A2", inheritance: RunVariant::PATERNAL)

      expect(derive).to eq({ described_class::TRANS_CONFIRMED => 2 })
    end
  end

  # `comp_het_group` holds one gene, so a variant in two groups is moved to its
  # best-evidenced one — which can leave the gene it came from stamped on a single
  # variant. A group of one is not a compound het: the pairing that justified it
  # is in the other group now. 12 of 59 groups on the first real run were that.
  describe "a group emptied by a variant moving to a better one" do
    it "is not stamped as a compound het" do
      # SHARED is in both genes. WEAK pairs with it under ALPHA (unphased); BETA
      # pairs with it under trans_confirmed, which outranks ALPHA and takes it.
      shared = plant(pos: 100, gene: "ALPHA;BETA", inheritance: RunVariant::MATERNAL)
      AlleleAnnotation.find_by!(allele_id: shared.allele_id)
                      .update!(payload: { "gene_symbol" => "ALPHA",
                                          "cnv_gene_symbols" => "BETA" })
      weak = plant(pos: 200, gene: "ALPHA")
      strong = plant(pos: 300, gene: "BETA", inheritance: RunVariant::PATERNAL)

      derive

      expect(group_at(shared)).to eq("BETA")
      expect(group_at(strong)).to eq("BETA")
      # ALPHA is left holding only `weak`, so it is not a group at all.
      expect(group_at(weak)).to be_nil
      expect(status_at(weak)).to be_nil
    end

    it "counts only what it stamped" do
      shared = plant(pos: 100, gene: "ALPHA", inheritance: RunVariant::MATERNAL)
      AlleleAnnotation.find_by!(allele_id: shared.allele_id)
                      .update!(payload: { "gene_symbol" => "ALPHA",
                                          "cnv_gene_symbols" => "BETA" })
      plant(pos: 200, gene: "ALPHA")
      plant(pos: 300, gene: "BETA", inheritance: RunVariant::PATERNAL)

      expect(derive).to eq({ described_class::TRANS_CONFIRMED => 2 })
    end
  end

  # VCF 4.3: "All phased genotypes that do not contain a PS subfield are assumed
  # to belong to the same phased set." GIAB's benchmarks are haplotype-resolved
  # and write 0|1 / 1|0 with no PS at all, so requiring a literal PS made
  # trans_phased — the route documented as the one that works for a singleton —
  # unreachable for exactly the files it exists for. All 29,337 calls in run 4
  # were phased; none could be compared.
  describe "a phased genotype carrying no phase set" do
    it "reads opposite haplotypes as trans" do
      plant(pos: 100, gene: "ATP13A2", genotype: "0|1")
      plant(pos: 200, gene: "ATP13A2", genotype: "1|0")

      expect(derive).to eq({ described_class::TRANS_PHASED => 2 })
    end

    it "does not call trans for the same haplotype" do
      plant(pos: 100, gene: "ATP13A2", genotype: "0|1")
      plant(pos: 200, gene: "ATP13A2", genotype: "0|1")

      expect(derive).to eq({ described_class::UNPHASED => 2 })
    end

    # The one thing "the same phased set" cannot mean. No caller phases across a
    # chromosome boundary, so two contigs are never one set.
    it "does not compare haplotypes across contigs" do
      a = plant(pos: 100, gene: "ATP13A2", genotype: "0|1")
      b = plant(pos: 200, gene: "ATP13A2", genotype: "1|0")
      Allele.find(b.allele_id).update!(chromosome_accession: "NC_000002.12",
                                       chrom_label: "chr2")

      expect(derive).to eq({ described_class::UNPHASED => 2 })
      expect(status_at(a)).to eq(RunVariant::COMP_HET_UNPHASED)
    end

    # An explicit PS is more specific than the contig and still wins.
    it "prefers a real phase set where one is present" do
      plant(pos: 100, gene: "ATP13A2", genotype: "0|1", phase_set: "100")
      plant(pos: 200, gene: "ATP13A2", genotype: "1|0", phase_set: "900")

      expect(derive).to eq({ described_class::UNPHASED => 2 })
    end

    # An unphased call locates nothing on a haplotype, contig or no contig.
    it "ignores an unphased genotype" do
      plant(pos: 100, gene: "ATP13A2", genotype: "0/1")
      plant(pos: 200, gene: "ATP13A2", genotype: "0/1")

      expect(derive).to eq({ described_class::UNPHASED => 2 })
    end

    # On the data, not the outcome, and deliberately. `haplotype` already returns
    # nil for "0/1", so dropping the `WHEN vc.phased` guard changes no result a
    # derivation can show — but it would stamp a phase set onto a call that has
    # none, and an unused wrong value is still a wrong value.
    it "gives an unphased call no phase set at all" do
      plant(pos: 100, gene: "ATP13A2", genotype: "0/1")
      plant(pos: 200, gene: "ATP13A2", genotype: "1|0")

      deriver = described_class.new(run)
      candidates = deriver.send(:candidates_for, proband).sort_by(&:run_variant_id)

      expect(candidates.map(&:phase_set)).to eq([ nil, "contig:NC_000001.11" ])
    end
  end

  # VCF's `*` ALT means the allele is absent because an upstream deletion removed
  # it. It is that deletion seen a second time, so pairing the two reports one
  # event as two hits in trans. Run 5 carried 765 of them, 22 inside a
  # compound-het group.
  describe "a spanning deletion" do
    def plant_star(pos:, gene:, genotype: "1|0")
      hash = Allele.canonical_hash(assembly_accession: run.assembly_accession,
        chromosome_accession: "NC_000001.11", pos: pos, ref: "ACGT", alt: "*")
      allele = Allele.create!(assembly_accession: run.assembly_accession,
        chromosome_accession: "NC_000001.11", chrom_label: "chr1", pos: pos,
        end_pos: pos + 3, ref: "ACGT", alt: "*", allele_hash: hash,
        variant_class: Allele::SPANNING)
      rv = RunVariant.create!(analysis_run: run, allele: allele)
      VariantCall.create!(analysis_run: run, sample: proband, allele: allele,
                          zygosity: VariantCall::HET, genotype: genotype,
                          phased: genotype.include?("|"))
      AlleleAnnotation.create!(allele: allele, analysis_run: run,
        source_key: AlleleAnnotation::NATIVE_SOURCE,
        match_method: AlleleAnnotation::MATCH_INGEST,
        payload: { "gene_symbol" => gene, "typeseq" => "exonic" })
      rv
    end

    it "is never a compound-het partner" do
      plant(pos: 100, gene: "ATP13A2", genotype: "0|1", typeseq: "exonic")
      plant_star(pos: 200, gene: "ATP13A2")

      expect(derive).to be_empty
    end

    it "does not stop two real variants from pairing around it" do
      plant(pos: 100, gene: "ATP13A2", genotype: "0|1", typeseq: "exonic")
      plant_star(pos: 150, gene: "ATP13A2")
      plant(pos: 200, gene: "ATP13A2", genotype: "1|0", typeseq: "exonic")

      expect(derive).to eq({ described_class::TRANS_PHASED => 2 })
    end
  end
end
