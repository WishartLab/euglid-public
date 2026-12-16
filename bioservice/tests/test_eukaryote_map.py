import json
from collections import Counter

import pytest

from variants.eukaryote_map import reference_genes, write_map


def test_gff_gene_geometry_keeps_contigs_strand_and_decodes_names(tmp_path):
    path = tmp_path / 'genes.gff'
    path.write_text('##gff-version 3\nI\ttest\tgene\t1\t10\t.\t-\t.\tID=g1;Name=Gene%3B1\n'
                    'I\ttest\tgene\t15\t20\t.\t-\t.\tID=g1;Name=Gene%3B1\n'
                    'II\ttest\tgene\t2\t8\t.\t+\t.\tID=g1;Name=Gene2\n')
    genes = reference_genes(path, 'gff3')
    assert len(genes) == 2
    assert genes[0] == {'contig': 'I', 'id': 'g1', 'name': 'Gene;1', 'start': 1, 'end': 20, 'strand': -1}


def test_gtf_without_gene_rows_uses_gene_id_exon_bounds(tmp_path):
    path = tmp_path / 'genes.gtf'
    path.write_text('I\ttest\texon\t10\t20\t.\t+\t.\tgene_id "g1"; gene_name "GENE1"; transcript_id "tx1";\n'
                    'I\ttest\texon\t30\t50\t.\t+\t.\tgene_id "g1"; gene_name "GENE1"; transcript_id "tx1";\n')
    assert reference_genes(path, 'gtf22')[0]['end'] == 50


def test_ambiguous_symbols_do_not_assign_variants_to_the_wrong_gene(tmp_path):
    genes = [{'contig': 'I', 'id': f'g{i}', 'name': 'DUPLICATE', 'start': i * 10, 'end': i * 10 + 5, 'strand': 1}
             for i in (1, 2)]
    write_map(tmp_path, genes, Counter({('I', 'unknown', 'DUPLICATE'): 3, ('I', 'g1', 'DUPLICATE'): 1}))
    result = json.loads((tmp_path / 'genome_map.json').read_text())
    assert result['unmapped_gene_annotations'] == 3
    assert result['affected_gene_count'] == 1
    rows = json.loads((tmp_path / 'map_genes/0.json').read_text())
    assert [g['variant_count'] for g in rows] == [1, 0]


def test_snpeff_intergenic_labels_are_not_counted_as_unplaced_genes(tmp_path):
    genes = [{'contig': 'chr1', 'id': f'gene-LOC{i}', 'name': f'LOC{i}', 'start': i * 100, 'end': i * 100 + 50,
              'strand': 1} for i in (1, 2)]
    hits = Counter({
        ('chr1', 'CHR_START-gene-LOC1', 'CHR_START-LOC1'): 5,      # before the first gene
        ('chr1', 'gene-LOC1-gene-LOC2', 'LOC1-LOC2'): 7,           # between two genes, hyphenated IDs
        ('chr1', 'gene-LOC2-CHR_END', 'LOC2-CHR_END'): 2,          # after the last gene
        ('chr1', 'gene-LOC2', 'LOC2'): 1,                          # a gene, placed
        ('chr1', 'gene-LOC9', 'LOC9'): 4,                          # a gene the reference lacks: unplaced
        ('chr2', 'gene-LOC1-gene-LOC2', 'LOC1-LOC2'): 3,           # those genes are not on chr2: unplaced
    })
    write_map(tmp_path, genes, hits)
    result = json.loads((tmp_path / 'genome_map.json').read_text())
    assert result['unmapped_gene_annotations'] == 7
    assert result['affected_gene_count'] == 1


def test_missing_gene_geometry_is_an_explicit_failure(tmp_path):
    path = tmp_path / 'genes.gff'
    path.write_text('##gff-version 3\n')
    with pytest.raises(ValueError, match='no gene coordinates'):
        reference_genes(path, 'gff3')
