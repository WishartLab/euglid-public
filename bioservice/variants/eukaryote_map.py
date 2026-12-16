"""Reference gene geometry and bounded CGView artifacts from the pinned annotation."""
import re
from collections import Counter, defaultdict
from urllib.parse import unquote

from variants.eukaryote_io import write_json


def reference_genes(path, fmt):
    genes = {}
    with open(path) as stream:
        for line in stream:
            if line.startswith('#') or not line.strip():
                continue
            fields = line.rstrip('\n').split('\t')
            if fmt == 'gff3':
                if fields[2] not in ('gene', 'pseudogene'):
                    continue
                attrs = {key: unquote(value) for key, value in
                         (part.split('=', 1) for part in fields[8].split(';') if '=' in part)}
                identifier = attrs.get('ID')
                name = attrs.get('Name') or attrs.get('gene') or attrs.get('locus_tag') or identifier
            else:
                attrs = dict(re.findall(r'(\w+)\s+"([^"]*)"', fields[8]))
                identifier = attrs.get('gene_id')
                name = attrs.get('gene_name') or identifier
            if not identifier:
                continue
            key = (fields[0], identifier)
            start, end = int(fields[3]), int(fields[4])
            gene = genes.setdefault(key, {'id': identifier, 'name': name, 'contig': fields[0],
                                         'start': start, 'end': end, 'strand': -1 if fields[6] == '-' else 1})
            gene['start'] = min(gene['start'], start)
            gene['end'] = max(gene['end'], end)
    if not genes:
        raise ValueError('The pinned annotation has no gene coordinates for the genome map')
    return sorted(genes.values(), key=lambda g: (g['contig'], g['start'], g['id']))


def _intergenic_label(contig, identifier, name, known_ids, known_names):
    """SnpEff names an intergenic_region after the genes either side of it, joined by
    a hyphen ("geneA-geneB"), with CHR_START or CHR_END at a sequence end. Such a label
    is not a gene that failed to link: it names no single gene. Gene IDs may contain
    hyphens themselves (gene-LOC1-gene-LOC2), so every split is tried."""
    for label, known in ((identifier, known_ids), (name, known_names)):
        if not label:
            continue
        if label.startswith('CHR_START-') or label.endswith('-CHR_END'):
            return True
        for at, char in enumerate(label):
            if char == '-' and (contig, label[:at]) in known and (contig, label[at + 1:]) in known:
                return True
    return False


def link_hits(genes, hits):
    """Annotated gene identities onto reference geometry: by gene ID within the contig,
    else by a name that is unique on that contig. `hits` maps (contig, gene ID, gene
    name) to a variant count. Returns per-gene counts, the identifier a gene filter
    should use for each gene, and the variant annotations that name a gene which could
    not be placed. SnpEff's intergenic labels name two flanking genes, not one, and are
    neither placed nor counted as unplaced."""
    names = Counter((g['contig'], g['name']) for g in genes)
    by_id = {(g['contig'], g['id']): g for g in genes}
    by_name = {(g['contig'], g['name']): g for g in genes if names[(g['contig'], g['name'])] == 1}
    counts = Counter()
    filter_ids = {}
    unresolved = 0
    for (contig, identifier, name), count in hits.items():
        gene = by_id.get((contig, identifier)) or by_name.get((contig, name))
        if gene is None:
            if not _intergenic_label(contig, identifier, name, by_id, names):
                unresolved += count
            continue
        key = (gene['contig'], gene['id'])
        counts[key] += count
        filter_ids[key] = identifier or name
    return counts, filter_ids, unresolved


def write_map(work, genes, hits):
    """Keep all geometry on disk, in bounded pages a map request reads only where they
    overlap. Variant positions live in the result's tables (variants.eukaryote_tables)."""
    write_json(work / 'reference_genes.json', genes)
    grouped = defaultdict(list)
    counts, filter_ids, unresolved = link_hits(genes, hits)
    for gene in genes:
        key = (gene['contig'], gene['id'])
        grouped[gene['contig']].append({**gene, 'variant_count': counts[key],
                                      'filter_gene': filter_ids.get(key, gene['id'])})
    (work / 'map_genes').mkdir()
    pages = []
    for contig, rows in grouped.items():
        for offset in range(0, len(rows), 1000):
            chunk = rows[offset:offset + 1000]
            name = f'map_genes/{len(pages)}.json'
            write_json(work / name, chunk)
            pages.append({'file': name, 'contig': contig, 'start': min(g['start'] for g in chunk),
                          'end': max(g['end'] for g in chunk), 'count': len(chunk)})
    write_json(work / 'genome_map.json', {'schema_version': 2, 'gene_pages': pages, 'gene_count': len(genes),
               'affected_gene_count': len(counts), 'unmapped_gene_annotations': unresolved})
