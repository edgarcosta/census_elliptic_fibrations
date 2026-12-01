"""Merge audited refinements into the F_2 release in collaborator coordinates."""

import argparse
from collections import Counter
import csv
from fractions import Fraction
from functools import lru_cache
import gzip
import io
import json
from pathlib import Path

MATS = [(1,0,0,1), (0,1,1,0), (1,1,0,1), (1,0,1,1), (0,1,1,1), (1,1,1,0)]


def mul(a, b):
    out = 0
    while b:
        if b & 1:
            out ^= a
        a <<= 1
        b >>= 1
    return out


def power(a, n):
    out = 1
    while n:
        if n & 1:
            out = mul(out, a)
        a = mul(a, a)
        n >>= 1
    return out


def divmod2(a, b):
    q = 0
    while a and a.bit_length() >= b.bit_length():
        s = a.bit_length() - b.bit_length()
        a ^= b << s
        q ^= 1 << s
    return q, a


def gcd(a, b):
    while b:
        a, b = b, divmod2(a, b)[1]
    return a


def normalized(a, b):
    assert b
    g = gcd(a, b)
    return divmod2(a, g)[0], divmod2(b, g)[0]


@lru_cache(None)
def images(s, t, degree):
    return [mul(power(s, j), power(t, degree-j)) for j in range(degree+1)]


def homogeneous(f, degree, s, t):
    assert degree >= f.bit_length()-1, (f, degree)
    result = 0
    for j, term in enumerate(images(s, t, degree)):
        if f >> j & 1:
            result ^= term
    return result


def base_change(a, b, weight, s, t):
    degree = max(a.bit_length()-1, weight+b.bit_length()-1)
    return normalized(homogeneous(a, degree, s, t),
                      homogeneous(b, degree-weight, s, t))


def transport(point, mi, p, w, a1):
    if not point:
        return []
    a, b, c, d = map(int, point)
    ma, mb, mc, md = MATS[mi]
    s, t = 2*md+mb, 2*mc+ma
    a, b = base_change(a, b, 4, s, t)
    c, d = base_change(c, d, 6, s, t)
    # Invert x_old=x_new+r and y_old=y_new+p*x_new+w after the base change.
    c, d = normalized(mul(c, b) ^ mul(mul(p, a), d) ^ mul(w, mul(b, d)), mul(b, d))
    rr = mul(p, p) ^ mul(a1, p)
    a, b = normalized(a ^ mul(rr, b), b)
    return list(map(str, (a, b, c, d)))


def check_model(key, package, mi, p, w):
    a1, a3, a4, a6 = key >> 29, key >> 22 & 127, key >> 13 & 511, key & 8191
    r = mul(p, p) ^ mul(a1, p)
    aa3 = a3 ^ mul(r, a1)
    aa4 = a4 ^ mul(p, a3) ^ mul(r, r) ^ mul(w ^ mul(r, p), a1)
    aa6 = a6 ^ mul(r, a4) ^ mul(mul(r, r), r) ^ mul(w, a3) ^ mul(w, w) ^ mul(mul(r, w), a1)
    ma, mb, mc, md = MATS[mi]
    s, t = 2*ma+mb, 2*mc+md
    got = [homogeneous(f, d, s, t) for f, d in zip((a1, aa3, aa4, aa6), (2,6,8,12))]
    expected = [package >> 29, package >> 22 & 127, package >> 13 & 511, package & 8191]
    assert got == expected, ('model change', key, package, got, expected)


def equation(point, codes):
    if not point:
        return
    a,b,c,d = map(int, point)
    assert b and d and normalized(a,b) == (a,b) and normalized(c,d) == (c,d)
    a1,a3,a4,a6 = codes
    b2, d2 = mul(b,b), mul(d,d)
    b3 = mul(b2,b)
    value = (mul(mul(c,c),b3) ^ mul(mul(mul(a1,a),c),mul(b2,d))
             ^ mul(mul(a3,c),mul(b3,d)) ^ mul(mul(mul(a,a),a),d2)
             ^ mul(mul(a4,a),mul(b2,d2)) ^ mul(a6,mul(b3,d2)))
    assert value == 0, ('curve equation', point, codes, value)


def json_rows(path):
    with (gzip.open(path, 'rt') if path.suffix == '.gz' else path.open()) as stream:
        yield from map(json.loads, stream)


def merge(args):
    mapping = {}
    for path in args.mapping:
        with path.open() as stream:
            for row in csv.DictReader(stream):
                package = int(row['our_key'])
                assert package not in mapping and row['n_smooth_min'] == '1'
                mapping[package] = tuple(int(row[n]) for n in ('upstream_key', 'M', 'p', 'w'))
    refinements = {}
    for path in args.refinements:
        for record in json_rows(path):
            package = int(record['key'])
            key = mapping[package][0]
            assert key not in refinements, ('duplicate refinement', key)
            refinements[key] = record
    counts = Counter(certified_by_basis=0, decided_by_exclusion=0, open=0)
    updates = set()
    with gzip.open(args.base / 'arithmetic.csv.gz', 'rt', newline='') as source:
        reader = csv.DictReader(source)
        fields = reader.fieldnames
        target = args.output / 'arithmetic.csv.gz'
        with gzip.GzipFile(filename=str(target), mode='wb', mtime=0) as compressed:
            with io.TextIOWrapper(compressed, encoding='ascii', newline='') as stream:
                writer = csv.DictWriter(stream, fields, lineterminator='\n')
                writer.writeheader()
                for row in reader:
                    key = int(row['key'])
                    record = refinements.get(key)
                    if record:
                        claims = record['claims']
                        basis = claims['mw_basis']
                        reg = Fraction(basis['value']['regulator'] if basis['status'] == 'exact'
                                       else claims['regulator']['value'])
                        sha = Fraction(row['sha_reg']) / reg
                        assert sha.denominator == 1 and int(sha) in list(map(int, row['sha_candidates'].split())), key
                        assert not row['regulator'] or Fraction(row['regulator']) == reg, key
                        if 'sha_order' in claims:
                            assert Fraction(claims['sha_order']['value']) == sha, key
                        if not row['sha_order']:
                            row.update(sha_order=str(sha), regulator=str(reg), sha_candidates=str(sha),
                                       split_method='basis' if basis['status'] == 'exact' else basis['method'])
                            counts['splits_decided'] += 1
                        updates.add(key)
                    counts['splits_remaining'] += not bool(row['sha_order'])
                    writer.writerow(row)
    assert len(updates) == len(refinements)
    paths = sorted(args.base.glob('mw-*.jsonl.gz'))
    for path in paths:
        with gzip.GzipFile(filename=str(args.output / path.name), mode='wb', mtime=0) as stream:
            for row in json_rows(path):
                key = row['key']
                record = refinements.get(key)
                if record:
                    package = int(record['key'])
                    _, mi, p, w = mapping[package]
                    a1 = key >> 29
                    check_model(key, package, mi, p, w)
                    codes = [a1, key >> 22 & 127, key >> 13 & 511, key & 8191]
                    claim = record['claims']['mw_basis']
                    if claim['status'] == 'exact':
                        assert row['basis_status'] == 'open', ('existing certified basis', key)
                        value = claim['value']
                        points = [transport(point, mi, p, w, a1) for point in value['basis']]
                        torsion = [transport(point, mi, p, w, a1) for point in value['torsion_points']]
                        for point in points + torsion:
                            equation(point, codes)
                        row.update(basis_status='certified', basis=points, gram_upper=value['gram']['upper'],
                                   torsion_points=torsion, certification_method=claim['method'])
                        row.pop('kind', None)
                        counts['bases_added'] += 1
                    else:
                        assert record['kind'] == 'decided-by-exclusion-generator-open'
                        assert row['basis_status'] == 'open' and row['basis'] is None
                        row['kind'] = record['kind']
                        counts['exclusion_records_added'] += 1
                stream.write((json.dumps(row, separators=(',', ':'))+'\n').encode('ascii'))
                counts['rows'] += 1
                counts['certified_by_basis' if row['basis_status'] == 'certified'
                       else 'decided_by_exclusion' if row.get('kind') == 'decided-by-exclusion-generator-open'
                       else 'open'] += 1
    assert counts['bases_added'] + counts['exclusion_records_added'] == len(refinements)
    args.summary.write_text(json.dumps(dict(counts), indent=2, sort_keys=True)+'\n', encoding='ascii')
    print(json.dumps(dict(counts), sort_keys=True))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--base', type=Path, required=True, help='Existing data/f2 directory')
    parser.add_argument('--output', type=Path, required=True, help='Destination data/f2 directory')
    parser.add_argument('--mapping', type=Path, nargs='+', required=True, help='Package-to-collaborator CSV maps')
    parser.add_argument('--refinements', type=Path, nargs='+', required=True,
                        help='Unique refinements verified by production/search_f2.py')
    parser.add_argument('--summary', type=Path, required=True)
    args = parser.parse_args()
    assert args.base.resolve() != args.output.resolve(), 'base and output must differ'
    args.output.mkdir(parents=True, exist_ok=True)
    merge(args)


if __name__ == '__main__':
    main()
