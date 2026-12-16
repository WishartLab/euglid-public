import csv
import json
import pytest
from services.similarity_artifacts import build, query


@pytest.fixture
def inputs(tmp_path):
    proteins = {name: dict(accession=name, gene_id=gene, symbol=symbol, contig=contig,
                          start=start, stop=start+299, strand=strand, length=100)
                for name, gene, symbol, contig, start, strand in [
                    ('A', '1', 'AAA', 'chr1', 1, 1), ('A2', '1', 'AAA', 'chr1', 1, 1),
                    ('B', '2', 'BBB', 'chr2', 100, -1), ('C', '3', 'CCC', 'chr1', 500, 1)]}
    contigs = [dict(id='chr1', label='I', length=1000), dict(id='chr2', label='II', length=1000)]
    tsv = tmp_path / 'similarity.tsv'
    return tsv, proteins, contigs


def write(tsv, rows):
    fields = 'query target pident alnlen qstart qend tstart tend evalue raw qlen tlen qcov tcov bits qaln taln'.split()
    with tsv.open('w') as out:
        writer = csv.DictWriter(out, fieldnames=fields, delimiter='\t')
        writer.writeheader()
        for q, t, identity, score in rows:
            writer.writerow(dict(query=q, target=t, pident=identity, alnlen=60, qstart=1, qend=60,
                                 tstart=11, tend=70, evalue=0, raw=score, qlen=100, tlen=100,
                                 qcov=.6, tcov=.6, bits=score/2, qaln='A'*60, taln='A'*60))


def test_bounded_queries_deduplicate_and_preserve_evidence(inputs):
    tsv, proteins, contigs = inputs
    write(tsv, [('A','B',90,100), ('B','A',91,101), ('A','A',100,100), ('A','A2',99,200), ('A','C',40,20)])
    overview = build(tsv, proteins, contigs, 'genome')
    assert overview['counts']['unique_pairs'] == 2
    assert overview['counts']['duplicate_rows'] == 1
    assert overview['counts']['same_gene_rows'] == 1
    page = query(tsv, limit=1)
    assert page['total'] == 2 and page['has_more']
    hit = page['hits'][0]
    assert hit['evalue'] == 0 and hit['identity'] == 91
    assert hit['qstart'] == 11 and hit['tstart'] == 1  # normalized reciprocal
    assert hit['query_coverage'] == 60 and hit['target']['strand'] == -1
    assert 'alignment' not in hit
    assert query(tsv, hit_id=hit['id'])['hit']['alignment']['query'] == 'A'*60
    assert query(tsv, offset=1, limit=1)['hits'][0]['identity'] == 40
    assert query(tsv, chromosome='chr2', target='chr1')['total'] == 1
    assert query(tsv, chromosome='chr1', target='chr2', start=1, stop=1)['total'] == 1
    assert query(tsv, chromosome='chr1', start=400, stop=450)['total'] == 0
    assert query(tsv, gene='bbb')['total'] == 1
    assert query(tsv, coverage=70)['total'] == 0
    assert query(tsv, max_evalue=0)['total'] == 2
    assert query(tsv, gene="' OR 1=1 --")['total'] == 0
    with pytest.raises(ValueError, match='rebuilt'):
        query(tsv, version='old')


def test_closest_keeps_each_genes_best_match(inputs):
    tsv, proteins, contigs = inputs
    write(tsv, [('A', 'B', 80, 100), ('A', 'C', 90, 50), ('B', 'C', 70, 60)])
    overview = build(tsv, proteins, contigs, 'genome')
    assert overview['counts']['closest_pairs'] == 2
    closest = query(tsv, closest=True)
    assert {(h['query']['accession'], h['target']['accession']) for h in closest['hits']} == {('A', 'B'), ('B', 'C')}
    assert closest['total'] == 2 and query(tsv)['total'] == 3
    assert sum(pair['closest'] for pair in overview['pairs']) == 2


def test_overlapping_loci_are_counted_not_indexed(inputs):
    tsv, proteins, contigs = inputs
    proteins['R'] = dict(accession='R', gene_id='9', symbol='RRR-CCC', contig='chr1',
                         start=450, stop=799, strand=1, length=100)
    write(tsv, [('R', 'C', 100, 300), ('R', 'B', 80, 100)])
    overview = build(tsv, proteins, contigs, 'genome')
    assert overview['counts']['overlapping_loci_rows'] == 1
    assert [h['target']['accession'] for h in query(tsv)['hits']] == ['R']
    assert query(tsv)['hits'][0]['query']['accession'] == 'B'


def test_failed_rebuild_keeps_previous_generation(inputs):
    tsv, proteins, contigs = inputs
    write(tsv, [('A','B',90,100)])
    good = build(tsv, proteins, contigs, 'genome')
    write(tsv, [('A','B','nan',100)])
    with pytest.raises(ValueError, match='Malformed'):
        build(tsv, proteins, contigs, 'genome')
    assert json.loads((tsv.parent/'similarity/manifest.json').read_text())['version'] == good['version']
    assert not list((tsv.parent/'similarity').glob('.building-*'))


def test_missing_and_unmapped_inputs_fail(inputs):
    tsv, proteins, contigs = inputs
    with pytest.raises(ValueError, match='missing'):
        build(tsv, proteins, contigs, 'genome')
    write(tsv, [('X','Y',90,100)])
    with pytest.raises(ValueError, match='No similarity matches map'):
        build(tsv, proteins, contigs, 'genome')
    tsv.write_text('query\ttarget\n')
    with pytest.raises(ValueError, match='headers'):
        build(tsv, proteins, contigs, 'genome')


def test_unknown_coverage_is_not_invented(inputs):
    tsv, proteins, contigs = inputs
    for p in proteins.values(): p['length'] = None
    tsv.write_text('query\ttarget\tpident\talnlen\tqstart\tqend\ttstart\ttend\tevalue\traw\nA\tB\t90\t60\t1\t60\t1\t60\t0\t100\n')
    build(tsv, proteins, contigs, 'genome')
    assert query(tsv)['hits'][0]['query_coverage'] is None
    assert query(tsv, coverage=1)['total'] == 0
    assert query(tsv, hit_id=1)['hit']['alignment'] is None


def test_zero_hits_is_valid_but_not_missing_data(inputs):
    tsv, proteins, contigs = inputs
    write(tsv, [])
    overview = build(tsv, proteins, contigs, 'genome')
    assert overview['counts']['unique_pairs'] == 0
    assert query(tsv)['hits'] == []


def test_api_contract_and_path_validation(inputs, monkeypatch):
    from fastapi.testclient import TestClient
    import main
    tsv, proteins, contigs = inputs
    monkeypatch.setattr(main.settings, 'data_dir', tsv.parent)
    catalog = tsv.parent/'catalog.json'
    catalog.write_text(json.dumps(dict(proteins=proteins, contigs=contigs)))
    write(tsv, [('A','B',90,100)])
    provenance = {'engine': 'MMseqs2', 'identity_method': 'residue identity', 'protein_selection': 'representative'}
    tsv.with_name(tsv.name + '.provenance.json').write_text(json.dumps(provenance))
    client = TestClient(main.app)
    headers = {'X-Bio-Service-Secret': main.settings.bio_service_secret}
    payload = dict(accession='genome', tsv_path=str(tsv), catalog_path=str(catalog))
    assert client.post('/similarity/build', json=payload).status_code == 401
    result = client.post('/similarity/build', json=payload, headers=headers)
    assert result.status_code == 200, result.text
    assert json.loads((tsv.parent/'similarity/manifest.json').read_text())['provenance'] == provenance
    payload = dict(tsv_path=str(tsv), version=result.json()['version'])
    assert client.post('/similarity/query', json=payload, headers=headers).json()['total'] == 1
    for extra in [dict(limit=501), dict(identity=-1), dict(start=2, stop=1), dict(start=1), dict(tsv_path='/etc/passwd'), dict(chromosome='bad')]:
        assert client.post('/similarity/query', json={**payload, **extra}, headers=headers).status_code == 422
    assert client.post('/similarity/query', json={**payload, 'hit_id':999}, headers=headers).status_code == 404
