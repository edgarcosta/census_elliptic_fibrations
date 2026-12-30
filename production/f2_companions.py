"""Generate F_2 companions from accepted lattice and candidate refinements."""

import argparse
import csv
from fractions import Fraction
import gzip
import hashlib
from itertools import zip_longest
import json
from math import gcd, isqrt
from pathlib import Path


CLAIMS = {'mw_lattice': 'mw-lattice.jsonl.gz', 'sha_candidates': 'sha-candidates.jsonl.gz'}


def lines(path):
    with (gzip.open(path, 'rb') if path.suffix == '.gz' else path.open('rb')) as stream:
        yield from stream


def csv_rows(path):
    with gzip.open(path, 'rt', encoding='ascii', newline='') as stream:
        yield from csv.DictReader(stream)


def square_divisors(n):
    assert type(n) is int and n > 0
    return [k*k for k in range(1, isqrt(n)+1) if n % (k*k) == 0]


def reduced_binary(upper):
    a, b, c = map(Fraction, upper)
    assert a > 0 and a*c > b*b, 'positive binary Gram matrix required'
    while True:
        if c < a:
            a, c = c, a
        shift = (2*b+a) // (2*a)
        c, b = c - 2*shift*b + shift*shift*a, b-shift*a
        if a <= c:
            return tuple(map(str, (a, abs(b), c)))


def check_refs(refs, root, cache):
    assert refs, 'missing evidence reference'
    for ref in refs:
        path = Path(ref['path'])
        assert not path.is_absolute() and '..' not in path.parts
        assert path.parts[:3] == ('data', 'f2', 'evidence'), path
        if path not in cache:
            payload = root / path
            with payload.open('rb') as stream:
                digest = hashlib.file_digest(stream, 'sha256').hexdigest()
            count = 0
            for line in lines(payload):
                json.loads(line)
                count += 1
            cache[path] = digest, count
        digest, count = cache[path]
        assert digest == ref['sha256'], ('evidence hash', path)
        assert type(ref['selector']['line']) is int and 1 <= ref['selector']['line'] <= count


def check_lattice(row, arithmetic, rank, root, cache):
    key = row['key']
    assert row['schema_version'] == 1 and row['rank'] == rank == 2, key
    regulator = Fraction(arithmetic['regulator'])
    assert Fraction(row['regulator']) == regulator, key
    survivors = row['survivors']
    assert survivors and row['lattice_status'] == ('unique' if len(survivors) == 1 else 'finite-list'), key
    constraints = row['constraints']
    denominator = constraints['pairing_denominator']
    assert type(denominator) is int and denominator > 0
    H = list(map(Fraction, constraints['subgroup_gram_upper']))
    assert len(H) <= 1, key
    assert constraints['height_bounds'], key
    for bound in constraints['height_bounds']:
        assert bound['outside'] in ('subgroup', 'rational-span') and type(bound['strict']) is bool
        assert Fraction(bound['value']) >= 0
    assert type(constraints['search_bound']) is int and constraints['search_bound'] >= 0
    grams = []
    for survivor in survivors:
        upper = survivor['gram_upper']
        a, b, c = map(Fraction, upper)
        assert a > 0 and 0 <= 2*b <= a <= c and a*c-b*b == regulator, key
        assert all((denominator*x).denominator == 1 for x in (a, b, c)), key
        assert upper == list(map(str, (a, b, c))), key
        grams.append(tuple(upper))
        assert survivor['subgroup_embeddings'], key
        for embedding in survivor['subgroup_embeddings']:
            matrix = embedding['matrix']
            assert len(matrix) == len(H), key
            if H:
                x, y = matrix[0]
                assert type(x) is type(y) is int
                assert a*x*x + 2*b*x*y + c*y*y == H[0], ('embedding Gram identity', key)
                assert embedding['saturation_index'] == gcd(x, y) > 0, key
            else:
                assert embedding['saturation_index'] == 1, key
    assert len(set(grams)) == len(grams), key
    assert row['certification_method']
    check_refs(row['certificate_refs'], root, cache)
    return grams


def check_candidates(records, key, arithmetic, br_disc, root, cache):
    assert records and all(r['key'] == key and r['schema_version'] == 1 for r in records), key
    orders = [r['order'] for r in records]
    assert orders == sorted(set(orders)) and all(type(q) is int and q > 0 and isqrt(q)**2 == q for q in orders), key
    retained = [r for r in records if r['disposition'] == 'retained']
    assert len(retained) == 1 and retained[0]['order'] == int(arithmetic['sha_order']), key
    kept = retained[0]
    derivation = kept['starting_set_derivation']
    assert derivation['rule'] == 'square-divisors-br-disc' and derivation['version'] == 1
    assert derivation['inputs']['br_disc'] == br_disc
    assert Fraction(derivation['inputs']['sha_reg']) == Fraction(arithmetic['sha_reg'])
    assert orders == kept['starting_candidates'] == square_divisors(br_disc), key
    check_refs(derivation['evidence_refs'], root, cache)
    for row in records:
        if row['disposition'] == 'retained':
            assert row['reasons'] == [], key
        else:
            assert row['disposition'] == 'excluded' and row['reasons'], ('exclusion evidence', key, row['order'])
            for reason in row['reasons']:
                assert reason['method'] and isinstance(reason['parameters'], dict), key
                check_refs(reason['evidence_refs'], root, cache)


def write_gzip(path, chunks):
    temporary = path.with_name(path.name + '.tmp')
    with temporary.open('wb') as raw:
        with gzip.GzipFile(filename='', fileobj=raw, mode='wb', mtime=0) as compressed:
            for chunk in chunks:
                compressed.write(chunk)
    temporary.replace(path)


def encoded(rows):
    for row in rows:
        yield (json.dumps(row, sort_keys=True, separators=(',', ':')) + '\n').encode('ascii')


def merge(args):
    sources = [args.refinements] + ([args.append] if args.append else [])
    claims = {name: {} for name in CLAIMS}
    for path in sources:
        for line in lines(path):
            assert line.endswith(b'\n'), ('refinement line ending', path)
            record = json.loads(line)
            for name in CLAIMS.keys() & record['claims'].keys():
                assert record['schema'] == 'census-refinement' and record['schema_version'] == 1 and record['q'] == 2
                key = record['release_key']
                assert key not in claims[name], ('duplicate companion claim', name, key)
                claim = record['claims'][name]
                assert claim['status'] == 'exact', (name, key)
                claims[name][key] = claim['value']
    ranks = {r['L_function_id']: int(r['analytic_rank']) for r in csv_rows(args.data / 'l-polynomials.csv.gz')}
    br_discs = {r['P2_id']: int(r['br_disc']) for r in csv_rows(args.data / 'p2-polynomials.csv.gz')}
    mw = (json.loads(line) for path in sorted(args.data.glob('mw-[0-9][0-9].jsonl.gz')) for line in lines(path))
    output = {name: [] for name in CLAIMS}
    seen = set()
    cache = {}
    root = args.data.resolve().parents[1]
    previous = -1
    for arithmetic, fibration, basis in zip_longest(csv_rows(args.data / 'arithmetic.csv.gz'),
                                                   csv_rows(args.data / 'fibrations.csv.gz'), mw):
        assert arithmetic and fibration and basis, 'table row count'
        key = int(arithmetic['key'])
        assert key == int(fibration['key']) == basis['key'] and key > previous, 'table key order'
        previous = key
        lattice = claims['mw_lattice'].get(key)
        candidates = claims['sha_candidates'].get(key)
        if lattice is not None or candidates is not None:
            seen.add(key)
        if lattice is not None:
            assert lattice['key'] == key
            grams = check_lattice(lattice, arithmetic, ranks[fibration['L_function_id']], root, cache)
            if basis['basis_status'] == 'certified':
                assert reduced_binary(basis['gram_upper']) in grams, ('basis outside survivors', key)
            else:
                output['mw_lattice'].append(lattice)
        if candidates is not None:
            check_candidates(candidates, key, arithmetic, br_discs[fibration['P2_id']], root, cache)
        if basis['basis_status'] == 'open':
            assert candidates is not None, ('missing candidate claim', key)
            output['sha_candidates'].extend(candidates)
        else:
            assert basis['basis_status'] == 'certified', key
    assert seen == set(claims['mw_lattice']) | set(claims['sha_candidates']), 'orphan companion claim'
    for name, filename in CLAIMS.items():
        write_gzip(args.data / filename, encoded(output[name]))
    if args.output_refinements:
        write_gzip(args.output_refinements, (line for source in sources for line in lines(source)))
    print(json.dumps({name: len(rows) for name, rows in output.items()}, sort_keys=True))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data', type=Path, required=True, help='Release data/f2 directory; only companions are written')
    parser.add_argument('--refinements', type=Path, required=True, help='Accepted JSONL or gzip JSONL refinements')
    parser.add_argument('--append', type=Path, help='New accepted companion claims, appended without rewriting earlier lines')
    parser.add_argument('--output-refinements', type=Path, help='Combined gzip JSONL refinements')
    args = parser.parse_args()
    assert not args.append or args.output_refinements, '--append requires --output-refinements'
    if args.output_refinements:
        assert args.output_refinements.resolve() not in {p.resolve() for p in (args.refinements, args.append) if p}
    merge(args)


if __name__ == '__main__':
    main()
