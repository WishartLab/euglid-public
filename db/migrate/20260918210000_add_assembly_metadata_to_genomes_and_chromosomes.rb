# The reference build reads two NCBI reports for every assembly and, until
# now, kept almost nothing from them. This adds the columns for what they
# carry (docs/GENOME_BROWSER_TRACKER.md D3, D4):
#
#   * chromosomes: the display name (I, II, MT, 2L, X), UCSC name, GenBank
#     accession, sequence-report role, assembly unit and molecule type. All
#     nullable and display-only — `chr_accession` stays the key everywhere.
#   * genomes: NCBI's assembly_stats / assembly_info / annotation_info blocks
#     as jsonb, plus the annotation release name as a plain column because
#     the gene-structure and variant-bundle passes are pinned to it.
#
# NULL means "never fetched" so `rake genomes:assembly_metadata` can tell a
# genome that still needs the backfill from one whose report had nothing.
class AddAssemblyMetadataToGenomesAndChromosomes < ActiveRecord::Migration[8.0]
  def change
    change_table :chromosomes, bulk: true do |t|
      t.string :name,
               comment: "NCBI chr_name from the sequence report (I, II, MT, 2L, X). Display only; chr_accession is the key."
      t.string :ucsc_name, comment: "UCSC-style name from the sequence report (chrI, chrM)."
      t.string :genbank_accession, comment: "GenBank accession of the same sequence (BK006936.2)."
      t.string :role,
               comment: "Sequence-report role: assembled-molecule, unlocalized-scaffold, unplaced-scaffold, alt-scaffold, fix-patch, novel-patch."
      t.string :assembly_unit, comment: "Sequence-report assembly unit: Primary Assembly, non-nuclear, ALT_REF_LOCI_n, PATCHES."
      t.string :molecule_type,
               comment: "Sequence-report assigned_molecule_location_type: Chromosome, Mitochondrion, Chloroplast, Linkage Group, ...; nil = not recorded."
    end

    change_table :genomes, bulk: true do |t|
      t.jsonb :assembly_stats,
              comment: "NCBI assembly_stats: N50/L50, contig and scaffold counts, total and ungapped length, gc_percent. nil = never fetched."
      t.jsonb :assembly_info,
              comment: "NCBI assembly_info subset: assembly_name, assembly_level, assembly_type, release_date, submitter, refseq_category, synonym, organelles. nil = never fetched."
      t.jsonb :annotation_info,
              comment: "NCBI annotation_info subset: name, provider, release_date, pipeline, method, busco. nil = never fetched."
      t.string :annotation_release,
               comment: "annotation_info.name (SGD R64-5-1, GCF_000001405.40-RS_2023_10): the annotation release the gene-structure and variant-bundle passes are pinned to."
    end
    add_index :genomes, :annotation_release
  end
end
