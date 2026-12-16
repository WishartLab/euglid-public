"""Contract and real-tool tests for non-human variant annotation."""
import gzip
import json
import os
from pathlib import Path

import pysam
import pytest

from config import settings
from pipelines.eukaryote_vcf import canonicalize_vcf, detail, export, normalize_vcf, parse_ann, run
from schemas import EukaryoteVcfRequest, VariantReferencePrepareRequest
from variants.eukaryote_tables import open_result
from variants.eukaryote_io import java, safe_path, sha256
from variants.eukaryote_reference import (normalize_annotation, prepare, protein_checks, sequence_aliases,
                                          verify_bundle)

ASSEMBLY = "GCF_000146045.2"
HEADER = ('##fileformat=VCFv4.2\n##contig=<ID=I,length=300>\n'
          '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
          '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">\n'
          '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Quality">\n')


def vcf_file(tmp_path, rows, samples=()):
    path = tmp_path / "input.vcf"
    path.write_text(HEADER + '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO'
                    + ('\tFORMAT\t' + '\t'.join(samples) if samples else '') + '\n' + rows)
    return path


def test_vcf_aliases_and_polyploid_calls_are_preserved(tmp_path):
    path = vcf_file(tmp_path, 'I\t4\t.\tG\tT\t50\tPASS\t.\tGT\t0/0/1/1\t0/.\t1\n', ['plant', 'partial', 'haploid'])
    out = tmp_path / 'canonical.vcf'
    receipt = canonicalize_vcf(path, out, {'I': 'NC_1.1'}, {'NC_1.1': 300}, ASSEMBLY)
    assert receipt['samples'] == ['plant', 'partial', 'haploid']
    assert 'NC_1.1\t4' in out.read_text()
    assert '0/0/1/1\t0/.\t1' in out.read_text()
    assert '##EUGLIDResearchUse=For research use only.' in out.read_text()


@pytest.mark.parametrize('row,match', [
    ('II\t4\t.\tG\tT\t50\tPASS\t.\n', 'names contig II \\(line 7\\), which is not a sequence of the selected reference'),
    ('I\t0\t.\tG\tT\t50\tPASS\t.\n', 'Out-of-bounds'),
    ('I\t4\t.\tG\t<DEL>\t50\tPASS\t.\n', "Unsupported allele '<DEL>'"),
    ('I\t4\t.\tG\t*\t50\tPASS\t.\n', r"Unsupported allele '\*'"),
    # An ambiguity code does not excuse a symbolic allele beside it.
    ('I\t4\t.\tW\t<NON_REF>\t50\tPASS\t.\n', "Unsupported allele '<NON_REF>'"),
    ('I\t4\t.\tG\tG\t50\tPASS\t.\n', 'Duplicate/reference'),
    ('I\t4\t.\tG\tT\n', 'Wrong number'),
])
def test_invalid_records_fail_explicitly(tmp_path, row, match):
    path = vcf_file(tmp_path, row)
    with pytest.raises(ValueError, match=match):
        canonicalize_vcf(path, tmp_path / 'out.vcf', {'I': 'I'}, {'I': 300}, ASSEMBLY)


def test_a_human_file_is_sent_to_the_human_form_by_its_contig_lengths(tmp_path):
    path = tmp_path / 'human.vcf'
    path.write_text('##fileformat=VCFv4.2\n##DeepVariant_version=1.6.0\n##contig=<ID=chr1,length=248956422>\n'
                    '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n')
    with pytest.raises(ValueError, match=r'^This VCF is human: contig chr1 is 248956422 bases, the GRCh38 length '
                                         r'\(header line 3\)\. Submit it on the Human VCF tab'):
        canonicalize_vcf(path, tmp_path / 'out.vcf', {'1': 'NC_003070.9'}, {'NC_003070.9': 30427671}, ASSEMBLY)
    # b37 names its chromosomes "1": still human, by length.
    path.write_text('##fileformat=VCFv4.2\n##contig=<ID=X,length=155270560>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n')
    with pytest.raises(ValueError, match='contig X is 155270560 bases, the GRCh37 length'):
        canonicalize_vcf(path, tmp_path / 'out.vcf', {'1': 'NC_003070.9'}, {'NC_003070.9': 30427671}, ASSEMBLY)


def test_a_chr1_of_another_length_is_not_called_human(tmp_path):
    path = tmp_path / 'mouse.vcf'
    path.write_text('##fileformat=VCFv4.2\n##contig=<ID=chr1,length=195471971>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n')
    with pytest.raises(ValueError) as refused:
        canonicalize_vcf(path, tmp_path / 'out.vcf', {'I': 'I'}, {'I': 300}, ASSEMBLY)
    assert str(refused.value) == (
        f'The VCF names contig chr1 (header line 2), which is not a sequence of the selected reference {ASSEMBLY}. '
        f'Check that the variants were called against {ASSEMBLY} and that the file uses that reference\'s sequence names.')


def test_ambiguity_codes_are_set_aside_and_counted(tmp_path):
    # Ensembl Plants' Arabidopsis dump copies TAIR10's W into REF (line 1,687,355).
    path = vcf_file(tmp_path, 'I\t4\t.\tG\tT\t50\tPASS\t.\n'
                              'I\t9\ttmp_1_10_T_TA\tW\tWA\t.\t.\t.\n'
                              'I\t12\t.\tA\tR,C\t.\t.\t.\n'
                              'I\t20\t.\tc\tg\t.\t.\t.\n')
    output = tmp_path / 'canonical.vcf'
    receipt = canonicalize_vcf(path, output, {'I': 'NC_1.1'}, {'NC_1.1': 300}, ASSEMBLY)
    rows = [line for line in output.read_text().splitlines() if not line.startswith('#')]
    assert [row.split('\t')[1] for row in rows] == ['4', '20']
    assert receipt['input_records'] == 4
    assert receipt['annotatable_records'] == 2
    assert receipt['ambiguous_records'] == {'count': 2, 'examples': [
        {'line': 8, 'contig': 'I', 'position': 9, 'ref': 'W', 'alt': 'WA'},
        {'line': 9, 'contig': 'I', 'position': 12, 'ref': 'A', 'alt': 'R,C'}]}


def test_record_cap_refuses_a_file_once_it_passes_the_limit(tmp_path):
    path = vcf_file(tmp_path, ''.join(f'I\t{position}\t.\tG\tT\t.\t.\t.\n' for position in (4, 5, 6)))
    receipt = canonicalize_vcf(path, tmp_path / 'ok.vcf', {'I': 'I'}, {'I': 300}, ASSEMBLY, max_records=3)
    assert receipt['input_records'] == 3
    with pytest.raises(ValueError, match=r'more than 2 records, the limit for other-eukaryote VCFs'):
        canonicalize_vcf(path, tmp_path / 'out.vcf', {'I': 'I'}, {'I': 300}, ASSEMBLY, max_records=2)


def test_the_request_carries_an_optional_record_cap():
    base = dict(job_id='job_ab', vcf_file_path='/x', bundle_manifest='/m', bundle_digest='0' * 64)
    assert EukaryoteVcfRequest(**base).max_records is None
    assert EukaryoteVcfRequest(**base, max_records=20_000_000).max_records == 20_000_000
    with pytest.raises(ValueError):
        EukaryoteVcfRequest(**base, max_records=0)


def test_a_file_of_only_ambiguity_codes_fails(tmp_path):
    path = vcf_file(tmp_path, 'I\t9\t.\tW\tWA\t.\t.\t.\n')
    with pytest.raises(ValueError, match='IUPAC ambiguity codes'):
        canonicalize_vcf(path, tmp_path / 'out.vcf', {'I': 'I'}, {'I': 300}, ASSEMBLY)


def bcftools_with_old_rec_tag():
    from services.vcf_normalization import bcftools_at_least, OLD_REC_SINCE
    return bcftools_at_least(*OLD_REC_SINCE)


@pytest.mark.skipif(not bcftools_with_old_rec_tag(), reason='needs bcftools >= 1.16 on PATH')
def test_normalizer_uppercases_soft_masked_padding_and_keeps_one_copy(tmp_path):
    # NCBI's Arabidopsis FASTA is soft-masked: left-aligning an insertion into a
    # lowercase run took its anchor base from the FASTA (`c  cT`), so the same
    # insertion submitted at 15 and at 11 survived as two "different" alleles.
    (tmp_path / 'ref.fa').write_text('>I\nGATAATAATActtttttttgACGTACGTACGTACGTACGT\n')
    path = tmp_path / 'input.vcf'
    path.write_text('##fileformat=VCFv4.2\n##contig=<ID=I,length=40>\n'
                    '##INFO=<ID=SRC,Number=1,Type=String,Description="Source">\n'
                    '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'
                    'I\t11\tfirst\tC\tCT\t.\t.\tSRC=a\n'
                    'I\t15\tsecond\tT\tTT\t.\t.\tSRC=b\n'
                    'I\t18\tthird\tT\tTT,A\t.\t.\tSRC=c\n')
    output = tmp_path / 'normalized.vcf.gz'
    receipt = normalize_vcf(path, tmp_path / 'ref.fa', output, tmp_path)
    with pysam.VariantFile(str(output)) as vcf:
        records = [(r.pos, r.id, r.ref, r.alts) for r in vcf]
    assert records == [(11, 'first', 'C', ('CT',)), (18, 'third', 'T', ('A',))]
    assert receipt['records'] == 2
    assert receipt['duplicates_removed'] == 2


def test_wrong_assembly_and_wrong_contig_length_fail(tmp_path):
    path = vcf_file(tmp_path, '')
    path.write_text(path.read_text().replace('##fileformat=VCFv4.2', '##fileformat=VCFv4.2\n##assembly=GCF_000146045.1'))
    with pytest.raises(ValueError, match='VCF declares'):
        canonicalize_vcf(path, tmp_path / 'out.vcf', {'I': 'I'}, {'I': 300}, ASSEMBLY)
    path = vcf_file(tmp_path, '')
    with pytest.raises(ValueError, match='length disagrees'):
        canonicalize_vcf(path, tmp_path / 'out.vcf', {'I': 'I'}, {'I': 400}, ASSEMBLY)


def test_stale_catalog_fields_cannot_masquerade_as_current_matches(tmp_path):
    path = vcf_file(tmp_path, 'I\t4\t.\tG\tT\t50\tPASS\tknown_AF=0.9;DP=12\n')
    path.write_text(path.read_text().replace('#CHROM', '##INFO=<ID=known_AF,Number=A,Type=Float,Description="Old annotation">\n#CHROM'))
    output = tmp_path / 'canonical.vcf'
    canonicalize_vcf(path, output, {'I': 'I'}, {'I': 300}, ASSEMBLY, ('known_',))
    assert 'known_AF' not in output.read_text()
    assert 'DP=12' in output.read_text()


def test_invalid_genotype_and_duplicate_samples_fail(tmp_path):
    path = vcf_file(tmp_path, 'I\t4\t.\tG\tT\t50\tPASS\t.\tGT\t0/2\n', ['plant'])
    with pytest.raises(ValueError, match='index exceeds'):
        canonicalize_vcf(path, tmp_path / 'out.vcf', {'I': 'I'}, {'I': 300}, ASSEMBLY)
    path = vcf_file(tmp_path, '', ['plant', 'plant'])
    with pytest.raises(ValueError, match='unique'):
        canonicalize_vcf(path, tmp_path / 'out.vcf', {'I': 'I'}, {'I': 300}, ASSEMBLY)


def test_truncated_gzip_fails(tmp_path):
    path = tmp_path / 'input.gz'
    path.write_bytes(gzip.compress((HEADER + '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n').encode())[:-8])
    with pytest.raises(EOFError):
        canonicalize_vcf(path, tmp_path / 'out.vcf', {'I': 'I'}, {'I': 300}, ASSEMBLY)


def test_ambiguous_alias_does_not_resolve(tmp_path):
    report = tmp_path / 'report.jsonl'
    report.write_text('\n'.join(json.dumps({'refseqAccession': name, 'chrName': 'ambiguous', 'length': 300}) for name in ['A', 'B']))
    aliases = sequence_aliases(report, {'A': 300, 'B': 300})
    assert 'ambiguous' not in aliases
    assert aliases['A'] == 'A'


def test_ncbi_gff3_structure_is_stated_for_snpeff(tmp_path):
    """SnpEff keys transcripts on `transcript_id`, reads `pseudogene` and `tRNA` as coding
    transcripts, and ignores RNA types it does not know; the normalized file must not
    leave it any of those inferences."""
    source = tmp_path / 'ncbi.gff'
    source.write_text('##gff-version 3\n##sequence-region NC_1.1 1 300\n'
        'NC_1.1\tRefSeq\tregion\t1\t300\t.\t+\t.\tID=NC_1.1:1..300;gbkey=Src\n'
        'NC_1.1\tRefSeq\tgene\t1\t30\t.\t+\t.\tID=gene-A;gene_biotype=protein_coding\n'
        'NC_1.1\tRefSeq\tmRNA\t1\t30\t.\t+\t.\tID=rna-NM_1.1;Parent=gene-A;transcript_id=NM_1.1\n'
        'NC_1.1\tRefSeq\texon\t1\t30\t.\t+\t.\tID=exon-NM_1.1-1;Parent=rna-NM_1.1;transcript_id=NM_1.1\n'
        'NC_1.1\tRefSeq\tCDS\t1\t30\t.\t+\t0\tID=cds-NP_1.1;Parent=rna-NM_1.1;protein_id=NP_1.1\n'
        'NC_1.1\tRefSeq\tpseudogene\t40\t60\t.\t+\t.\tID=gene-P;gene_biotype=pseudogene;pseudo=true\n'
        'NC_1.1\tRefSeq\tmRNA\t40\t60\t.\t+\t.\tID=rna-P;Parent=gene-P;pseudo=true\n'
        'NC_1.1\tRefSeq\tCDS\t40\t60\t.\t+\t0\tID=cds-P;Parent=rna-P;protein_id=NP_P.1;pseudo=true\n'
        'NC_1.1\tRefSeq\tgene\t70\t90\t.\t-\t.\tID=gene-T;gene_biotype=tRNA\n'
        'NC_1.1\tRefSeq\ttRNA\t70\t90\t.\t-\t.\tID=rna-T;Parent=gene-T\n'
        'NC_1.1\tRefSeq\texon\t70\t90\t.\t-\t.\tID=exon-T;Parent=rna-T\n'
        'NC_1.1\tRefSeq\tgene\t100\t120\t.\t+\t.\tID=gene-TLC;gene_biotype=telomerase_RNA\n'
        'NC_1.1\tRefSeq\ttelomerase_RNA\t100\t120\t.\t+\t.\tID=rna-TLC;Parent=gene-TLC\n'
        'NC_1.1\tRefSeq\texon\t100\t120\t.\t+\t.\tID=exon-TLC;Parent=rna-TLC\n'
        'NC_1.1\tRefSeq\tgene\t130\t170\t.\t+\t.\tID=gene-TY;gene_biotype=protein_coding\n'
        'NC_1.1\tRefSeq\tmRNA\t130\t170\t.\t+\t.\tID=rna-TY;Parent=gene-TY\n'
        'NC_1.1\tRefSeq\tCDS\t130\t150\t.\t+\t0\tID=cds-TY;Parent=rna-TY;protein_id=NP_TY.1;exception=ribosomal slippage\n'
        'NC_1.1\tRefSeq\tCDS\t149\t170\t.\t+\t0\tID=cds-TY;Parent=rna-TY;protein_id=NP_TY.1;exception=ribosomal slippage\n'
        'NC_1.1\tRefSeq\tgene\t180\t200\t.\t+\t.\tID=gene-R;gene_biotype=rRNA\n'
        'NC_1.1\tRefSeq\texon\t180\t200\t.\t+\t.\tID=exon-R;Parent=gene-R\n'
        'NC_1.1\tRefSeq\tgene\t210\t240\t.\t+\t.\tID=gene-M;gene_biotype=miRNA\n'
        'NC_1.1\tRefSeq\tprimary_transcript\t210\t240\t.\t+\t.\tID=rna-M;Parent=gene-M\n'
        'NC_1.1\tRefSeq\tmiRNA\t215\t235\t.\t+\t.\tID=rna-M-1;Parent=rna-M\n'
        'NC_1.1\tRefSeq\texon\t215\t235\t.\t+\t.\tID=exon-M-1;Parent=rna-M-1\n')
    target = tmp_path / 'genes.gff'
    proteins, coding, structure = normalize_annotation(source, target, {'NC_1.1': 'NC_1.1'}, {'NC_1.1': 300}, 'gff3')
    rows = {fields[8].split(';')[0][3:]: fields for fields in
            (line.split('\t') for line in target.read_text().splitlines() if not line.startswith('#'))}
    assert 'transcript_id' not in target.read_text() and '##sequence-region' not in target.read_text()
    assert rows['rna-NM_1.1'][8] == 'ID=rna-NM_1.1;transcript_biotype=protein_coding;Parent=gene-A'
    assert rows['gene-P'][2] == 'gene' and 'transcript_biotype=pseudogene' in rows['rna-P'][8]
    assert 'transcript_biotype=non_coding' in rows['rna-T'][8]
    assert rows['rna-TLC'][2] == 'transcript' and 'transcript_biotype=non_coding' in rows['rna-TLC'][8]
    assert 'transcript_biotype=non_coding' in rows['rna-TY'][8]
    assert rows['gene-R-transcript'][2:9] == ['transcript', '180', '200', '.', '+', '.',
                                             'ID=gene-R-transcript;Parent=gene-R;transcript_biotype=non_coding']
    assert rows['exon-R'][8].endswith('Parent=gene-R-transcript')
    assert rows['rna-M-1'][8].endswith('Parent=gene-M') and rows['rna-M'][8].endswith('Parent=gene-M')
    assert proteins == {'NP_1.1': {'rna-NM_1.1'}} and coding == 4
    assert structure['excluded'] == {'rna-P': ('gene-P', 'pseudogene'), 'rna-TY': ('gene-TY', 'exception=ribosomal slippage')}
    assert structure['biotypes'] == {'rna-NM_1.1': 'protein_coding', 'rna-P': 'pseudogene', 'rna-T': 'non_coding',
                                     'rna-TLC': 'non_coding', 'rna-TY': 'non_coding', 'gene-R-transcript': 'non_coding',
                                     'rna-M-1': 'non_coding'}


def test_trans_spliced_and_multipart_genes_are_removed_and_reported(tmp_path):
    """Arabidopsis TAIR10.1: plastid rps12 and mitochondrial nad1/nad2/nad5 are one `gene`
    row per part, parts on both strands, and nad1's mRNA runs 450745..234132 on a 367,808 bp
    contig. SnpEff cannot hold such a gene; the whole reference must not fail on it."""
    source = tmp_path / 'organelle.gff'
    source.write_text('##gff-version 3\n'
        'NC_MT.1\tRefSeq\tgene\t100\t120\t-\t.\t.\tID=gene-nad1;Name=nad1;exception=trans-splicing;gene_biotype=protein_coding;part=1\n'
        'NC_MT.1\tRefSeq\tgene\t200\t240\t?\t.\t.\tID=gene-nad1;Name=nad1;exception=trans-splicing;gene_biotype=protein_coding;part=2\n'
        'NC_MT.1\tRefSeq\tmRNA\t290\t240\t?\t.\t.\tID=rna-nad1;Parent=gene-nad1;exception=RNA editing%2C trans-splicing\n'
        'NC_MT.1\tRefSeq\texon\t100\t120\t-\t.\t.\tID=exon-nad1-1;Parent=rna-nad1\n'
        'NC_MT.1\tRefSeq\tCDS\t100\t120\t-\t.\t0\tID=cds-YP_1.1;Parent=rna-nad1;protein_id=YP_1.1;exception=RNA editing%2C trans-splicing\n'
        'NC_MT.1\tRefSeq\tCDS\t200\t240\t+\t.\t0\tID=cds-YP_1.1;Parent=rna-nad1;protein_id=YP_1.1;exception=RNA editing%2C trans-splicing\n'
        'NC_MT.1\tRefSeq\texon\t200\t240\t+\t.\t.\tID=id-nad1-2;Parent=gene-nad1;gbkey=exon\n'
        'NC_MT.1\tRefSeq\tgene\t250\t270\t+\t.\t.\tID=gene-cox1;Name=cox1;gene_biotype=protein_coding\n'
        'NC_MT.1\tRefSeq\tmRNA\t250\t270\t+\t.\t.\tID=rna-cox1;Parent=gene-cox1\n'
        'NC_MT.1\tRefSeq\texon\t250\t270\t+\t.\t.\tID=exon-cox1;Parent=rna-cox1\n'
        'NC_MT.1\tRefSeq\tCDS\t250\t270\t+\t.\t0\tID=cds-YP_2.1;Parent=rna-cox1;protein_id=YP_2.1\n')
    target = tmp_path / 'genes.gff'
    proteins, coding, structure = normalize_annotation(source, target, {'NC_MT.1': 'NC_MT.1'}, {'NC_MT.1': 300}, 'gff3')
    written = target.read_text()
    assert 'nad1' not in written and 'YP_1.1' not in written
    assert 'ID=rna-cox1;transcript_biotype=protein_coding;Parent=gene-cox1' in written
    assert proteins == {'YP_2.1': {'rna-cox1'}} and coding == 1
    assert set(structure['removed']) == {'gene-nad1', 'rna-nad1', 'exon-nad1-1', 'cds-YP_1.1', 'id-nad1-2'}
    assert set(structure['removed'].values()) == {'exception=trans-splicing'}
    assert structure['excluded'] == {'rna-nad1': ('gene-nad1', 'exception=trans-splicing')}
    # A wrapped span is removed and named even without the exception attribute; a
    # coordinate past the end of the contig on an ordinary gene is still fatal.
    source.write_text(source.read_text().replace('exception=trans-splicing;', '').replace('%2C trans-splicing', ''))
    _, _, structure = normalize_annotation(source, target, {'NC_MT.1': 'NC_MT.1'}, {'NC_MT.1': 300}, 'gff3')
    assert structure['excluded']['rna-nad1'] == ('gene-nad1', 'multipart gene')
    source.write_text(source.read_text().replace('exon-cox1;Parent=rna-cox1', 'exon-cox1;Parent=rna-cox1').replace(
        'exon\t250\t270\t+\t.\t.\tID=exon-cox1', 'exon\t250\t400\t+\t.\t.\tID=exon-cox1'))
    with pytest.raises(ValueError, match='out-of-bounds'):
        normalize_annotation(source, target, {'NC_MT.1': 'NC_MT.1'}, {'NC_MT.1': 300}, 'gff3')


def test_a_gene_across_the_origin_of_a_circular_contig_is_removed_and_reported(tmp_path):
    """Bombyx mori GCF_030269925.1: COX3 is 15095..15883 on a 15,643 bp circular
    mitochondrion, written past the contig's end, which refused the whole genome."""
    region = 'NC_MT.1\tRefSeq\tregion\t1\t300\t.\t+\t.\tID=NC_MT.1:1..300;Is_circular=true;genome=mitochondrion\n'
    genes = ('NC_MT.1\tRefSeq\tgene\t250\t320\t.\t+\t.\tID=gene-COX3;Name=COX3;gene_biotype=protein_coding\n'
        'NC_MT.1\tRefSeq\tmRNA\t250\t320\t.\t+\t.\tID=rna-COX3;Parent=gene-COX3\n'
        'NC_MT.1\tRefSeq\texon\t250\t320\t.\t+\t.\tID=exon-COX3-1;Parent=rna-COX3\n'
        'NC_MT.1\tRefSeq\tCDS\t250\t320\t.\t+\t0\tID=cds-NP_3.1;Parent=rna-COX3;protein_id=NP_3.1\n'
        'NC_MT.1\tRefSeq\tgene\t10\t30\t.\t+\t.\tID=gene-COX1;gene_biotype=protein_coding\n'
        'NC_MT.1\tRefSeq\tmRNA\t10\t30\t.\t+\t.\tID=rna-COX1;Parent=gene-COX1\n'
        'NC_MT.1\tRefSeq\texon\t10\t30\t.\t+\t.\tID=exon-COX1-1;Parent=rna-COX1\n'
        'NC_MT.1\tRefSeq\tCDS\t10\t30\t.\t+\t0\tID=cds-NP_1.1;Parent=rna-COX1;protein_id=NP_1.1\n')
    source = tmp_path / 'mito.gff'
    source.write_text('##gff-version 3\n' + region + genes)
    target = tmp_path / 'genes.gff'
    proteins, coding, structure = normalize_annotation(source, target, {'NC_MT.1': 'NC_MT.1'}, {'NC_MT.1': 300}, 'gff3')
    written = target.read_text()
    assert 'COX3' not in written and 'NP_3.1' not in written
    assert proteins == {'NP_1.1': {'rna-COX1'}} and coding == 1
    assert structure['excluded'] == {'rna-COX3': ('gene-COX3', 'spans the origin of a circular contig')}
    # The same overrun on a contig not declared circular is still a malformed file.
    source.write_text('##gff-version 3\n' + region.replace('Is_circular=true;', '') + genes)
    with pytest.raises(ValueError, match='out-of-bounds'):
        normalize_annotation(source, target, {'NC_MT.1': 'NC_MT.1'}, {'NC_MT.1': 300}, 'gff3')


def test_a_pseudogene_flagged_only_on_its_cds_is_not_protein_checked(tmp_path):
    """T. brucei GCF_000002445.2: retrotransposon remnants are an mRNA with no gene whose
    CDS alone says pseudo=true; read as coding, SnpEff could not translate 11 of them."""
    source = tmp_path / 'tbrucei.gff'
    source.write_text('##gff-version 3\n'
        'NC_1.1\tRefSeq\tmRNA\t1\t61\t.\t+\t.\tID=rna-NC_1.1:1..61;gbkey=mRNA\n'
        'NC_1.1\tRefSeq\texon\t1\t61\t.\t+\t.\tID=exon-NC_1.1:1..61-1;Parent=rna-NC_1.1:1..61\n'
        'NC_1.1\tRefSeq\tCDS\t1\t61\t.\t+\t0\tID=cds-NC_1.1:1..61;Parent=rna-NC_1.1:1..61;pseudo=true;'
        'product=retrotransposon hot spot protein (RHS%2C pseudogene)\n'
        'NC_1.1\tRefSeq\tgene\t100\t160\t.\t+\t.\tID=gene-A;gene_biotype=protein_coding\n'
        'NC_1.1\tRefSeq\tmRNA\t100\t160\t.\t+\t.\tID=rna-A;Parent=gene-A\n'
        'NC_1.1\tRefSeq\texon\t100\t160\t.\t+\t.\tID=exon-A;Parent=rna-A\n'
        'NC_1.1\tRefSeq\tCDS\t100\t159\t.\t+\t0\tID=cds-XP_1.1;Parent=rna-A;protein_id=XP_1.1\n')
    target = tmp_path / 'genes.gff'
    proteins, _, structure = normalize_annotation(source, target, {'NC_1.1': 'NC_1.1'}, {'NC_1.1': 300}, 'gff3')
    model = 'rna-NC_1.1:1..61-transcript'
    assert structure['biotypes'][model] == 'pseudogene'
    assert structure['excluded'][model] == ('rna-NC_1.1:1..61', 'pseudogene')
    assert structure['biotypes']['rna-A'] == 'protein_coding'
    assert proteins == {'XP_1.1': {'rna-A'}}


def test_identifiers_are_made_safe_for_ann(tmp_path):
    """TAIR10.1 names transcripts `rna-gnl|JCVI|mRNA.AT4G00085.1`; SnpEff copies the ID
    into the `|`-separated ANN field and every such record comes back with 18 fields."""
    source = tmp_path / 'tair.gff'
    source.write_text('##gff-version 3\n'
        'NC_1.1\tRefSeq\tgene\t1\t60\t.\t+\t.\tID=gene-AT1;gene_biotype=protein_coding\n'
        'NC_1.1\tRefSeq\tmRNA\t1\t60\t.\t+\t.\tID=rna-gnl|JCVI|mRNA.AT1.1;Parent=gene-AT1\n'
        'NC_1.1\tRefSeq\texon\t1\t60\t.\t+\t.\tID=exon-gnl|JCVI|mRNA.AT1.1-1;Parent=rna-gnl|JCVI|mRNA.AT1.1\n'
        'NC_1.1\tRefSeq\tCDS\t1\t60\t.\t+\t0\tID=cds-NP_1.1;Parent=rna-gnl|JCVI|mRNA.AT1.1;protein_id=NP_1.1\n')
    target = tmp_path / 'genes.gff'
    proteins, coding, structure = normalize_annotation(source, target, {'NC_1.1': 'NC_1.1'}, {'NC_1.1': 300}, 'gff3')
    written = target.read_text()
    assert '|' not in written
    assert 'ID=rna-gnl_JCVI_mRNA.AT1.1;transcript_biotype=protein_coding;Parent=gene-AT1' in written
    assert 'ID=exon-gnl_JCVI_mRNA.AT1.1-1;Parent=rna-gnl_JCVI_mRNA.AT1.1' in written
    assert proteins == {'NP_1.1': {'rna-gnl_JCVI_mRNA.AT1.1'}}
    source.write_text(source.read_text() + 'NC_1.1\tRefSeq\tmRNA\t1\t60\t.\t+\t.\tID=rna-gnl_JCVI_mRNA.AT1.1;Parent=gene-AT1\n')
    with pytest.raises(ValueError, match='collide'):
        normalize_annotation(source, target, {'NC_1.1': 'NC_1.1'}, {'NC_1.1': 300}, 'gff3')


def test_protein_check_input_only_covers_coding_transcripts(tmp_path):
    source = tmp_path / 'proteins.fa'
    source.write_text('>NP_1.1 kept\nMEE\n>NP_TY.1 excluded transcript\nMKK\n')
    target = tmp_path / 'protein.fa'
    assert protein_checks(source, target, {'NP_1.1': {'rna-NM_1.1', 'rna-NM_1.2'}}) == 2
    assert target.read_text() == '>rna-NM_1.1\nMEE\n>rna-NM_1.2\nMEE\n'
    assert protein_checks(source, target, None) == 2  # GTF: protein IDs are transcript IDs
    assert target.read_text().startswith('>NP_1.1\n')
    with pytest.raises(ValueError, match='empty'):
        protein_checks(source, target, {})


def test_ann_records_split_into_transcripts_and_consequences():
    # Filters over these (same-transcript gene/impact/consequence, sample depth) are
    # tested against the result tables in test_eukaryote_tables.py.
    annotations = parse_ann(['T|synonymous_variant&splice_region_variant|LOW|geneA|a|transcript|tx1|protein_coding|1/1|c.6A>G|p.Glu2Glu|||||'])
    assert annotations[0]['consequences'] == ['synonymous_variant', 'splice_region_variant']
    with pytest.raises(ValueError, match='invalid ANN'):
        parse_ann(['T|HIGH'])


def test_java_comes_from_java_bin_before_path(tmp_path, monkeypatch):
    """The service's PATH under `conda run -n euglid` has no Java; SnpEff's env does."""
    jar = tmp_path / 'snpEff.jar'
    jar.write_bytes(b'')
    monkeypatch.setattr(settings, 'snpeff_jar', jar)
    monkeypatch.setattr(settings, 'eukaryote_java_heap', '1g')
    monkeypatch.setattr('shutil.which', lambda name: None)
    monkeypatch.setattr(settings, 'java_bin', None)
    with pytest.raises(ValueError, match='JAVA_BIN'):
        java('snpeff')
    monkeypatch.setattr(settings, 'java_bin', tmp_path / 'missing-java')
    with pytest.raises(ValueError, match='JAVA_BIN'):
        java('snpeff')
    binary = tmp_path / 'java'
    binary.write_text('#!/bin/sh\n')
    binary.chmod(0o755)
    monkeypatch.setattr(settings, 'java_bin', binary)
    assert java('snpeff') == [str(binary), '-Xmx1g', '-jar', str(jar)]


def test_paths_cannot_escape_through_symlinks(tmp_path):
    root = tmp_path / 'root'
    root.mkdir()
    outside = tmp_path / 'secret'
    outside.write_text('not an artifact')
    (root / 'linked').symlink_to(outside)
    with pytest.raises(ValueError, match='outside'):
        safe_path(root / 'linked', root)


@pytest.fixture
def real_reference(tmp_path, monkeypatch):
    for name in ('snpeff_jar', 'snpeff_config', 'snpsift_jar'):
        value = getattr(settings, name)
        if not value or not Path(value).is_file():
            if os.environ.get('EUGLID_REQUIRE_EUKARYOTE_TOOLS') == '1':
                pytest.fail(f'{name} is required')
            pytest.skip('Set SNPEFF_JAR, SNPEFF_CONFIG and SNPSIFT_JAR to run real annotation tests')
    monkeypatch.setattr(settings, 'data_dir', tmp_path)
    monkeypatch.setattr(settings, 'uploads_dir', tmp_path / 'uploads')
    monkeypatch.setattr(settings, 'eukaryote_java_heap', '512m')
    monkeypatch.setattr('pipelines.eukaryote_vcf.progress', lambda *args: None)
    dna = 'ATG' + 'GAA' * 28 + 'TAA' + 'A' * 210
    (tmp_path / 'ref.fa').write_text('>I\n' + dna + '\n')
    (tmp_path / 'genes.gff').write_text('##gff-version 3\n'
        'I\ttest\tgene\t1\t90\t.\t+\t.\tID=gene1;Name=GENE1\n'
        'I\ttest\tmRNA\t1\t90\t.\t+\t.\tID=tx1;Parent=gene1;Name=tx1\n'
        'I\ttest\texon\t1\t90\t.\t+\t.\tID=ex1;Parent=tx1\n'
        'I\ttest\tCDS\t1\t90\t.\t+\t0\tID=cds1;Parent=tx1;protein_id=P1\n')
    (tmp_path / 'proteins.fa').write_text('>P1\nM' + 'E' * 28 + '*\n')
    (tmp_path / 'report.jsonl').write_text(json.dumps({'sequenceName': 'I', 'chrName': 'chrI', 'length': 300}) + '\n')
    catalog = tmp_path / 'catalog.vcf'
    catalog.write_text(HEADER + '##INFO=<ID=AF,Number=A,Type=Float,Description="Frequency">\n'
                      '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'
                      'I\t4\tknown\tG\tT\t.\tPASS\tAF=0.25\n')
    request = VariantReferencePrepareRequest(bundle_id=1, assembly_accession=ASSEMBLY, annotation_release='test-1', preparation={
        'organism': 'Synthetic yeast test reference', 'taxonomy_id': 4932, 'annotation_provider': 'test',
        'fasta': str(tmp_path / 'ref.fa'), 'annotation': str(tmp_path / 'genes.gff'),
        'proteins': str(tmp_path / 'proteins.fa'), 'sequence_report': str(tmp_path / 'report.jsonl'),
        'nuclear_code': 'Standard', 'sources': [{'name': 'known', 'path': str(catalog), 'version': '1',
                                               'assembly_accession': ASSEMBLY, 'fields': ['AF']}]})
    result = prepare(request)
    return tmp_path, result, request


def test_real_snpeff_snpsift_pipeline_and_matching_export(real_reference):
    root, bundle, _ = real_reference
    upload = root / 'uploads' / 'job_abc'
    upload.mkdir(parents=True)
    path = vcf_file(upload, 'I\t4\t.\tG\tT,C\t50\tPASS\t.\tGT:DP:GQ\t0/1:30:50\n'
                           'I\t6\t.\tA\tG\t50\tPASS\t.\tGT:DP:GQ\t1/1:40:60\n', ['plant'])
    req = EukaryoteVcfRequest(job_id='job_abc', vcf_file_path=str(path), bundle_manifest=bundle['manifest_path'],
                             bundle_digest=bundle['digest'], sources=['known'])
    result = run(req)
    assert result.success, result.error
    manifest_path = Path(result.artifacts['eukaryote_manifest'])
    manifest = json.loads(manifest_path.read_text())
    assert manifest['total'] == 3 and manifest['schema_version'] == 2
    tables = open_result(manifest_path)
    details = [detail(tables, ordinal) for ordinal in range(manifest['total'])]
    stop = next(row for row in details if row['position'] == 4 and row['alt'] == 'T')
    other = next(row for row in details if row['position'] == 4 and row['alt'] == 'C')
    assert stop['impact'] == 'HIGH'
    assert stop['consequence'] == 'stop_gained'
    assert stop['info']['known_AF'] == [0.25]
    assert 'known_AF' not in other['info']
    assert any(row['consequence'] == 'synonymous_variant' for row in details)
    assert stop['calls']['plant']['genotype'] == '0/1'
    assert stop['original_record'] == 'I|4|G|T,C|1'
    genome_map = json.loads((manifest_path.parent / 'genome_map.json').read_text())
    assert genome_map['affected_gene_count'] == 1
    assert genome_map['unmapped_gene_annotations'] == 0
    mapped_gene = json.loads((manifest_path.parent / genome_map['gene_pages'][0]['file']).read_text())[0]
    assert mapped_gene == {'id': 'gene1', 'name': 'GENE1', 'contig': 'I', 'start': 1, 'end': 90,
                           'strand': 1, 'variant_count': 3, 'filter_gene': 'gene1'}
    assert tables.rows({}, 0)[0]['gene'] == 'GENE1'
    assert tables.summary({'impact': 'HIGH'})['total'] == 1
    assert tables.gene_hits({'impact': 'HIGH'}) == {('I', 'gene1', 'GENE1'): 1}
    exported = export('job_abc', str(manifest_path), 1, {'impact': 'HIGH'})
    with pysam.VariantFile(exported['path']) as vcf:
        records = list(vcf)
    assert len(records) == 1 and records[0].alts == ('T',)
    assert run(req).success  # Idempotent retry of the same published artifacts.


def test_real_failed_catalogue_is_recorded_and_the_job_finishes(real_reference, monkeypatch):
    # A catalogue is optional: SnpSift failing must not fail the annotation.
    from pipelines import eukaryote_vcf
    root, bundle, _ = real_reference
    upload = root / 'uploads' / 'job_ca7'
    upload.mkdir(parents=True)
    path = vcf_file(upload, 'I\t4\t.\tG\tT\t50\tPASS\t.\tGT:DP:GQ\t0/1:30:50\n', ['plant'])
    real_run_tool = eukaryote_vcf.run_tool

    def snpsift_fails(args, work, name, output=None):
        if name.startswith('snpsift_'):
            raise ValueError(f'{name} failed; check the {name} tool log')
        return real_run_tool(args, work, name, output)

    monkeypatch.setattr(eukaryote_vcf, 'run_tool', snpsift_fails)
    req = EukaryoteVcfRequest(job_id='job_ca7', vcf_file_path=str(path), bundle_manifest=bundle['manifest_path'],
                             bundle_digest=bundle['digest'], sources=['known'])
    result = run(req)
    assert result.success, result.error
    manifest_path = Path(result.artifacts['eukaryote_manifest'])
    manifest = json.loads(manifest_path.read_text())
    assert manifest['receipt']['sources'] == [{
        'name': 'known', 'status': 'failed', 'version': '1',
        'reason': 'snpsift_known failed; check the snpsift_known tool log', 'log': 'snpsift_known.log'}]
    assert 'snpsift_sha256' not in manifest['receipt']['tools']
    stop = detail(open_result(manifest_path), 0)
    assert stop['impact'] == 'HIGH' and stop['consequence'] == 'stop_gained'
    assert not any(name.startswith('known_') for name in stop['info'])
    assert not list(manifest_path.parent.glob('enriched_*'))


def test_real_bundle_keeps_the_compressed_catalogue_only(real_reference):
    _, result, _ = real_reference
    directory = Path(result['manifest_path']).parent
    files = json.loads(Path(result['manifest_path']).read_text())['files']
    assert 'source_known.vcf.gz' in files and (directory / 'source_known.vcf.gz.tbi').exists()
    assert 'source_known.vcf' not in files and not (directory / 'source_known.vcf').exists()


def test_real_reference_checksum_and_missing_artifacts_fail(real_reference):
    _, result, _ = real_reference
    fasta = Path(result['manifest_path']).parent / 'reference.fa'
    fasta.write_text(fasta.read_text() + '\n')
    with pytest.raises(ValueError, match='checksum failed'):
        verify_bundle(result['manifest_path'], result['digest'])


def test_real_normalizer_ref_mismatch_fails(real_reference):
    root, result, _ = real_reference
    path = vcf_file(root, 'I\t4\t.\tA\tT\t50\tPASS\t.\n')
    with pytest.raises(ValueError, match='normalize failed'):
        normalize_vcf(path, Path(result['manifest_path']).parent / 'reference.fa', root / 'bad.vcf.gz', root)


def test_real_empty_vcf_has_explicit_empty_result(real_reference):
    root, bundle, _ = real_reference
    upload = root / 'uploads' / 'job_def'
    upload.mkdir(parents=True)
    path = vcf_file(upload, '')
    result = run(EukaryoteVcfRequest(job_id='job_def', vcf_file_path=str(path), bundle_manifest=bundle['manifest_path'], bundle_digest=bundle['digest']))
    assert result.success, result.error
    manifest = json.loads(Path(result.artifacts['eukaryote_manifest']).read_text())
    assert manifest['total'] == 0
    assert manifest['pages'] == 0
    assert json.loads((Path(result.artifacts['eukaryote_manifest']).parent / 'genome_map.json').read_text())['affected_gene_count'] == 0


def test_real_sites_only_duplicates_and_ambiguity_codes_are_reported_not_fatal(real_reference):
    root, bundle, _ = real_reference
    upload = root / 'uploads' / 'job_5175'
    upload.mkdir(parents=True)
    path = vcf_file(upload, 'I\t4\tcatalog_a\tG\tT\t.\t.\t.\n'
                            'I\t4\tcatalog_b\tG\tT\t.\t.\t.\n'
                            'I\t9\ttmp_I_10_A_AT\tW\tWA\t.\t.\t.\n')
    result = run(EukaryoteVcfRequest(job_id='job_5175', vcf_file_path=str(path),
                                     bundle_manifest=bundle['manifest_path'], bundle_digest=bundle['digest']))
    assert result.success, result.error
    manifest = json.loads(Path(result.artifacts['eukaryote_manifest']).read_text())
    assert manifest['total'] == 1
    assert manifest['receipt']['validation']['input_records'] == 3
    assert manifest['receipt']['validation']['ambiguous_records']['count'] == 1
    assert manifest['receipt']['normalization']['duplicates_removed'] == 1


def test_real_duplicate_calls_with_samples_fail_before_snpeff(real_reference):
    root, bundle, _ = real_reference
    upload = root / 'uploads' / 'job_d0b5'
    upload.mkdir(parents=True)
    path = vcf_file(upload, 'I\t4\t.\tG\tT\t50\tPASS\t.\tGT\t0/1\n'
                            'I\t4\t.\tG\tT\t50\tPASS\t.\tGT\t1/1\n', ['plant'])
    result = run(EukaryoteVcfRequest(job_id='job_d0b5', vcf_file_path=str(path),
                                     bundle_manifest=bundle['manifest_path'], bundle_digest=bundle['digest']))
    assert not result.success
    assert 'Duplicate normalized allele: 1 record repeats' in result.error
    assert not list(upload.glob('.eukaryote_*/snpeff.log'))


def test_http_processing_contract_requires_secret(monkeypatch):
    from fastapi.testclient import TestClient
    import main
    from pipelines import eukaryote_vcf
    from schemas import PipelineResult

    payload = {'job_id': 'job_abc123', 'vcf_file_path': '/tmp/input.vcf',
               'bundle_manifest': '/tmp/manifest.json', 'bundle_digest': 'a' * 64, 'sources': []}
    calls = []

    def fake_run(req):
        calls.append(req)
        return PipelineResult(job_id=req.job_id, success=True,
                              artifacts={'eukaryote_manifest': '/tmp/job_abc123/eukaryote/manifest.json'})

    monkeypatch.setattr(eukaryote_vcf, 'run', fake_run)
    with TestClient(main.app) as client:
        assert client.post('/process/eukaryote-vcf', json=payload).status_code == 401
        assert not calls
        response = client.post('/process/eukaryote-vcf', json=payload,
                               headers={'X-Bio-Service-Secret': settings.bio_service_secret})
    assert response.status_code == 200
    assert response.json()['artifacts']['eukaryote_manifest'].endswith('/eukaryote/manifest.json')
    assert calls[0].bundle_digest == payload['bundle_digest']


def test_http_export_reports_failure_and_rejects_raw_expressions(monkeypatch):
    from fastapi.testclient import TestClient
    import main
    from pipelines import eukaryote_vcf

    def fail(*args):
        raise ValueError('Annotated VCF checksum failed')

    monkeypatch.setattr(eukaryote_vcf, 'export', fail)
    payload = {'job_id': 'job_abc123', 'manifest_path': '/tmp/manifest.json', 'selection_id': 1,
               'filters': {'impact': 'HIGH'}}
    with TestClient(main.app) as client:
        headers = {'X-Bio-Service-Secret': settings.bio_service_secret}
        assert client.post('/variants/eukaryote/results/export', json=payload).status_code == 401
        response = client.post('/variants/eukaryote/results/export', json=payload, headers=headers)
        assert response.json() == {'success': False, 'path': None, 'error': 'Annotated VCF checksum failed'}
        payload['filters'] = {'expression': 'exec(command)'}
        assert client.post('/variants/eukaryote/results/export', json=payload, headers=headers).status_code == 422


def test_real_snpeff_builds_a_mitochondrion_on_ncbi_code_3(tmp_path, monkeypatch):
    """C6. SnpEff's Yeast_Mitochondrial table lacks NCBI code 3's GTG start, so a
    fungal mitochondrion had no exact table. The bundle now carries NCBI's own
    definition, and the protein check passes only if SnpEff translates with it:
    the CDS starts at GTG and reads TGA as tryptophan."""
    from Bio.Data import CodonTable
    from variants.eukaryote_import import ncbi_table_definition
    for name in ('snpeff_jar', 'snpeff_config'):
        value = getattr(settings, name)
        if not value or not Path(value).is_file():
            pytest.skip('Set SNPEFF_JAR and SNPEFF_CONFIG to run real annotation tests')
    monkeypatch.setattr(settings, 'data_dir', tmp_path)
    monkeypatch.setattr(settings, 'eukaryote_java_heap', '512m')
    nuclear = 'ATG' + 'GAA' * 28 + 'TAA' + 'A' * 210
    mito = 'GTG' + 'TGA' * 5 + 'GAA' * 20 + 'TAA' + 'A' * 200
    (tmp_path / 'ref.fa').write_text(f'>I\n{nuclear}\n>Mito\n{mito}\n')
    mito_cds_end = 3 * (1 + 5 + 20 + 1)
    (tmp_path / 'genes.gff').write_text('##gff-version 3\n'
        'I\ttest\tgene\t1\t90\t.\t+\t.\tID=gene1;Name=GENE1\n'
        'I\ttest\tmRNA\t1\t90\t.\t+\t.\tID=tx1;Parent=gene1;Name=tx1\n'
        'I\ttest\texon\t1\t90\t.\t+\t.\tID=ex1;Parent=tx1\n'
        'I\ttest\tCDS\t1\t90\t.\t+\t0\tID=cds1;Parent=tx1;protein_id=P1\n'
        f'Mito\ttest\tgene\t1\t{mito_cds_end}\t.\t+\t.\tID=gene2;Name=COX9\n'
        f'Mito\ttest\tmRNA\t1\t{mito_cds_end}\t.\t+\t.\tID=tx2;Parent=gene2;Name=tx2\n'
        f'Mito\ttest\texon\t1\t{mito_cds_end}\t.\t+\t.\tID=ex2;Parent=tx2\n'
        f'Mito\ttest\tCDS\t1\t{mito_cds_end}\t.\t+\t0\tID=cds2;Parent=tx2;protein_id=P2;transl_table=3\n')
    (tmp_path / 'proteins.fa').write_text('>P1\nM' + 'E' * 28 + '*\n>P2\nM' + 'W' * 5 + 'E' * 20 + '*\n')
    (tmp_path / 'report.jsonl').write_text(
        json.dumps({'sequenceName': 'I', 'chrName': 'chrI', 'length': len(nuclear)}) + '\n' +
        json.dumps({'sequenceName': 'Mito', 'chrName': 'MT', 'length': len(mito)}) + '\n')
    request = VariantReferencePrepareRequest(bundle_id=2, assembly_accession=ASSEMBLY, annotation_release='test-1', preparation={
        'organism': 'Synthetic yeast with a mitochondrion', 'taxonomy_id': 4932, 'annotation_provider': 'test',
        'fasta': str(tmp_path / 'ref.fa'), 'annotation': str(tmp_path / 'genes.gff'),
        'proteins': str(tmp_path / 'proteins.fa'), 'sequence_report': str(tmp_path / 'report.jsonl'),
        'nuclear_code': 'Standard', 'codon_tables': {'Mito': 'NCBI_3'},
        'custom_codon_tables': {'NCBI_3': ncbi_table_definition(CodonTable.unambiguous_dna_by_id[3])}})

    result = prepare(request)

    manifest = json.loads(Path(result['manifest_path']).read_text())
    assert manifest['request']['preparation']['custom_codon_tables'].keys() == {'NCBI_3'}
    assert 'codon.NCBI_3 :' in (Path(result['manifest_path']).parent / 'snpeff.config').read_text()


def test_verify_bundle_hashes_unchanged_files_once_per_process(tmp_path, monkeypatch):
    """C6. A submission re-hashed the whole bundle (5.5 GB for mouse) every time."""
    import variants.eukaryote_reference as reference
    monkeypatch.setattr(settings, 'data_dir', tmp_path)
    bundle = tmp_path / 'variant_references' / 'bundle_7'
    bundle.mkdir(parents=True)
    data = bundle / 'sequences.fa'
    data.write_text('>I\nACGT\n')
    manifest = bundle / 'manifest.json'
    manifest.write_text(json.dumps({'files': {'sequences.fa': sha256(data)}}))
    calls = []
    real = reference.sha256
    monkeypatch.setattr(reference, 'sha256', lambda path: calls.append(Path(path).name) or real(path))
    reference._VERIFIED.clear()

    reference.verify_bundle(manifest)
    reference.verify_bundle(manifest)
    assert calls.count('sequences.fa') == 1
    assert calls.count('manifest.json') == 2

    data.write_text('>I\nACGG\n')
    os.utime(data, ns=(data.stat().st_atime_ns, data.stat().st_mtime_ns + 1_000_000_000))
    with pytest.raises(ValueError, match='checksum failed: sequences.fa'):
        reference.verify_bundle(manifest)


def test_a_submission_with_no_variant_records_is_refused_in_words(tmp_path):
    path = vcf_file(tmp_path, '')

    with pytest.raises(ValueError, match=r"^The VCF has no variant records: it holds header lines only\."):
        canonicalize_vcf(path, tmp_path / 'out.vcf', {'I': 'I'}, {'I': 300}, ASSEMBLY, require_records=True)
    # A catalogue's emptiness is for the bundle build to judge.
    assert canonicalize_vcf(path, tmp_path / 'out.vcf', {'I': 'I'}, {'I': 300}, ASSEMBLY)["input_records"] == 0


def test_a_cut_short_compressed_vcf_raises_a_truncation_error_the_pipeline_words(tmp_path):
    from services.upload_integrity import TRUNCATION_ERRORS
    rows = ''.join(f'I\t{i}\t.\tG\tT\t50\tPASS\t.\n' for i in range(1, 300)) * 40
    data = gzip.compress((HEADER + '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n' + rows).encode())
    path = tmp_path / 'input.vcf.gz'
    path.write_bytes(data[: len(data) // 2])

    with pytest.raises(TRUNCATION_ERRORS):
        canonicalize_vcf(path, tmp_path / 'out.vcf', {'I': 'I'}, {'I': 300}, ASSEMBLY, require_records=True)
