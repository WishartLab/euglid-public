# Where the relational reference downloads live.
#
# This is deliberately *not* the annotation catalog inventory. Those are the bulk
# per-locus files — gnomAD, dbNSFP, dbSNP, the interval catalogs — and they are
# owned by the Python annotation service, which reports the paths and checksums
# it used back in each run's receipts. Duplicating that list here is what would
# let the two sides drift.
#
# These files are different in kind: gene- and disease-level knowledge that is
# parsed once into PostgreSQL and then queried as ordinary tables. Rails does
# that load, so Rails owns these paths.
class ReferenceKnowledgeSources
  class MissingSource < StandardError; end

  def self.current = @current ||= new

  def self.reset! = @current = nil

  attr_reader :knowledge_root, :annotations_root

  def initialize(knowledge_root: nil, annotations_root: nil)
    @knowledge_root = knowledge_root || ENV.fetch("VARIANT_KNOWLEDGE_ROOT", "/mnt/data/euglid/knowledge")
    @annotations_root = annotations_root || ENV.fetch("VARIANT_ANNOTATIONS_ROOT", "/mnt/data/euglid/annotations")
  end

  def files
    @files ||= {
      "hpo_terms" => knowledge("hpo/hp.obo"),
      "hpo_gene_phenotype" => knowledge("hpo/genes_to_phenotype.txt"),
      "hpo_gene_disease" => knowledge("hpo/genes_to_disease.txt"),
      "hpo_disease_phenotype" => knowledge("hpo/phenotype.hpoa"),
      "mondo" => knowledge("mondo/releases/v2026-08-04/mondo.obo"),
      "gencc" => knowledge("gencc/gencc-submissions.tsv"),
      "clingen_validity" => knowledge("clingen/2026-08-05/clingen_gene_disease_validity.csv"),
      "clingen_dosage" => knowledge("clingen/2026-08-05/clingen_dosage_genes_and_regions.csv"),
      # Written by `rake annotations:fetch_cspec` (ClingenSpecificationFetcher),
      # which also keeps a dated copy beside it.
      "clingen_cspec" => knowledge("clingen/cspec/cspec-released.json"),
      "g2p" => knowledge("g2p/g2p-all.csv"),
      "cgd" => knowledge("cgd/CGD.txt.gz"),
      # Licensed. `rake annotations:fetch_omim` writes each release to its own
      # dated folder (OMIM regenerates the files daily) and points `current` at
      # it, so a refresh needs no code change.
      "omim_genemap" => knowledge("omim/current/genemap2.txt"),
      # gnomAD's gene-level products, as distinct from its per-locus sites VCFs:
      # one row per gene, so they belong in a table rather than behind a tabix seek.
      "gnomad_constraint" => annotation("gnomAD/source/GRCh38/v4.1.1/constraint/gnomad.v4.1.1.constraint_metrics.tsv.bgz"),
      "gnomad_lof_curation" => annotation("gnomAD/source/GRCh38/v4.1.1/lof_curation/incomplete_penetrance_curation_results.csv"),
      # ClinVar's relational sidecars. The variant table itself is already loaded;
      # these add the per-submitter detail behind an aggregate classification, and
      # the literature attached to it.
      #
      # summary_of_conflicting_interpretations.txt is deliberately not here. It is
      # 1.8 GB and 1.9 M rows, and every one of those rows is a self-join of this
      # submission file: two submissions for one variation plus the rank distance
      # between their classifications. Loading it would store the cross product of
      # something we already hold. ClinvarEvidenceRunAnnotator derives conflict the
      # other way round — from the classification tally — which costs nothing extra
      # and answers for every variation rather than only the pre-computed pairs.
      "clinvar_citations" => annotation("clinvar/tab_delimited/var_citations.txt"),
      "clinvar_submissions" => annotation("clinvar/tab_delimited/submission_summary.txt.gz")
    }.freeze
  end

  def fetch(name)
    files.fetch(name) { raise MissingSource, "unknown reference source #{name.inspect}" }
  end

  def require_file!(path)
    raise MissingSource, "reference source missing: #{path}" unless File.file?(path)
    raise MissingSource, "reference source unreadable: #{path}" unless File.readable?(path)
    path
  end

  private

  def knowledge(relative) = File.join(knowledge_root, relative)
  def annotation(relative) = File.join(annotations_root, relative)
end
