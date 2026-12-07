import gzip
import hashlib
import json
from fractions import Fraction
from math import gcd, isqrt
from pathlib import Path

DATA = Path(__file__).resolve().parents[2] / 'data/f2'


def rows(name):
    with gzip.open(DATA / name, 'rt', encoding='ascii') as stream:
        yield from map(json.loads, stream)


def check_refs(refs, identities):
    assert refs
    for ref in refs:
        path = Path(ref['path'])
        assert not path.is_absolute() and '..' not in path.parts
        assert path.parts[:3] == ('data', 'f2', 'evidence')
        if ref['path'] not in identities:
            payload = DATA.parents[1] / path
            digest = hashlib.sha256(payload.read_bytes()).hexdigest()
            with gzip.open(payload, 'rt', encoding='ascii') as stream:
                records = [json.loads(line) for line in stream]
            identities[ref['path']] = digest, len(records)
        digest, count = identities[ref['path']]
        assert ref['sha256'] == digest
        assert 1 <= ref['selector']['line'] <= count


def test_mw_lattices(open_rows, identities=None):
    identities = {} if identities is None else identities
    previous = -1
    counts = {'unique': 0, 'finite-list': 0}
    for row in rows('mw-lattice.jsonl.gz'):
        key = row['key']
        assert key > previous and key in open_rows, key
        previous = key
        values, rank, br_disc = open_rows[key]
        assert row['schema_version'] == 1 and row['rank'] == rank == 2, key
        assert Fraction(row['regulator']) == Fraction(values['regulator']), key
        survivors = row['survivors']
        assert survivors and row['lattice_status'] == ('unique' if len(survivors) == 1 else 'finite-list'), key
        counts[row['lattice_status']] += 1
        seen = set()
        constraints = row['constraints']
        D = constraints['pairing_denominator']
        assert type(D) is int and D > 0
        H = list(map(Fraction, constraints['subgroup_gram_upper']))
        assert len(H) <= 1
        for bound in constraints['height_bounds']:
            assert type(bound['strict']) is bool and bound['outside'] in ('subgroup', 'rational-span')
            assert Fraction(bound['value']) >= 0
        assert type(constraints['search_bound']) is int and constraints['search_bound'] >= 0
        for survivor in survivors:
            a, b, c = map(Fraction, survivor['gram_upper'])
            assert a > 0 and 0 <= 2*b <= a <= c and a*c-b*b == Fraction(row['regulator']), key
            assert all((D*x).denominator == 1 for x in (a, b, c)), key
            assert (a, b, c) not in seen, key
            seen.add((a, b, c))
            assert survivor['subgroup_embeddings'], key
            for embedding in survivor['subgroup_embeddings']:
                matrix = embedding['matrix']
                assert len(matrix) == len(H)
                if H:
                    x, y = matrix[0]
                    assert type(x) is type(y) is int
                    assert a*x*x + 2*b*x*y + c*y*y == H[0], key
                    assert embedding['saturation_index'] == gcd(x, y) > 0, key
                else:
                    assert embedding['saturation_index'] == 1
        assert row['certification_method']
        check_refs(row['certificate_refs'], identities)
    assert counts == {'unique': 683, 'finite-list': 74}, counts


def test_sha_candidates(open_rows, identities=None):
    identities = {} if identities is None else identities
    groups = {}
    previous = (-1, -1)
    for row in rows('sha-candidates.jsonl.gz'):
        pair = row['key'], row['order']
        assert pair > previous, pair
        previous = pair
        assert row['schema_version'] == 1 and pair[0] in open_rows, pair
        q = pair[1]
        assert type(q) is int and q > 0 and isqrt(q)**2 == q, pair
        groups.setdefault(pair[0], []).append(row)
        if row['disposition'] == 'excluded':
            assert row['reasons'], pair
            for reason in row['reasons']:
                assert reason['method'] and isinstance(reason['parameters'], dict), pair
                check_refs(reason['evidence_refs'], identities)
        else:
            assert row['disposition'] == 'retained' and row['reasons'] == [], pair
            assert q == int(open_rows[pair[0]][0]['sha_order']), pair
    assert set(groups) == set(open_rows)
    for key, group in groups.items():
        retained = [r for r in group if r['disposition'] == 'retained']
        assert len(retained) == 1, key
        retained = retained[0]
        starting = retained['starting_candidates']
        assert starting == sorted({r['order'] for r in group}), key
        derivation = retained['starting_set_derivation']
        assert derivation['rule'] == 'square-divisors-br-disc' and derivation['version'] == 1
        N = open_rows[key][2]
        assert N == derivation['inputs']['br_disc']
        assert Fraction(derivation['inputs']['sha_reg']) == Fraction(open_rows[key][0]['sha_reg'])
        assert starting == [n*n for n in range(1, isqrt(N)+1) if N % (n*n) == 0], key
        check_refs(derivation['evidence_refs'], identities)
