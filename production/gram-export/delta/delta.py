import argparse
from collections import Counter
import gzip
import itertools
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
from run import check_one, lines, read, request, require, save, sha

RELEASE = 'd3915d54c6005bd59fdc4703b4babba810d09bf7'
ENGINE = '83392779263ddb4bab3314292b85d0dbdcd6e109'
SOURCE = ROOT.parent / 'orbit'


def verify_package():
    manifest = read(ROOT / 'hashes.json')
    for name, expected in manifest.items():
        require(sha(ROOT / name) == expected, 'package changed: ' + name)
    return sha(ROOT / 'hashes.json')


def select():
    package_id = verify_package()
    collection = read(SOURCE / 'collected/collection.json')
    require(collection['release']['release_commit'] == RELEASE, 'release changed')
    prepared = read(SOURCE / 'prepared/manifest.json')
    require(sha(SOURCE / 'prepared/manifest.json') == collection['production']['prepared_manifest_sha256'],
            'prepared manifest changed')
    for name, expected in collection['files'].items():
        require(sha(SOURCE / 'collected' / name) == expected, 'source export changed: ' + name)
    with gzip.open(SOURCE / 'collected/without-exact-gram.jsonl.gz', 'rt', encoding='ascii') as f:
        missing = {r['key']: r for r in map(json.loads, f) if r['reason'] != 'open_basis'}
    require(len(missing) == collection['counts']['unresolved'], 'wrong delta population')
    rows = {}
    inputs = {}
    for shard in sorted({int(k) % 256 for k in missing}):
        path = SOURCE / f'prepared/rows-{shard:04}.jsonl'
        require(sha(path) == prepared['files'][path.name], 'source shard changed')
        inputs[path.name] = sha(path)
        for row in lines(path):
            if row['key'] in missing:
                require(row['key'] not in rows, 'duplicate delta input')
                require(row['rho'] == missing[row['key']]['rho'], 'delta rank changed')
                require(row['discriminants'] == missing[row['key']]['discriminants'], 'delta discriminant changed')
                require(row['sha_order'] == missing[row['key']]['sha_order'], 'delta Sha changed')
                rows[row['key']] = row
    require(rows.keys() == missing.keys(), 'missing delta input')
    (ROOT / 'input.jsonl').write_text(''.join(json.dumps(rows[k], separators=(',', ':')) + '\n'
                                           for k in sorted(rows, key=int)), encoding='ascii')
    save(ROOT / 'selection.json', dict(count=len(rows), package_id=package_id,
        release_commit=RELEASE, engine_commit=ENGINE, input_sha256=sha(ROOT / 'input.jsonl'),
        source_collection_sha256=sha(SOURCE / 'collected/collection.json'),
        source_prepared_manifest_sha256=sha(SOURCE / 'prepared/manifest.json'),
        source_shards=inputs, previous_reasons=Counter(r['reason'] for r in missing.values())))


def worker(index):
    package_id = verify_package()
    os.sched_setaffinity(0, {read(ROOT / 'cpus.json')[index]})
    require(os.nice(0) == 19, 'worker must run at nice 19')
    selection = read(ROOT / 'selection.json')
    require(sha(ROOT / 'input.jsonl') == selection['input_sha256'], 'delta input changed')
    rows = list(lines(ROOT / 'input.jsonl'))[index::4]
    folder = ROOT / f'results-{index}'
    folder.mkdir()
    source = folder / 'input.jsonl'
    source.write_text(''.join(json.dumps(r, separators=(',', ':')) + '\n' for r in rows), encoding='ascii')
    magma = Path(shutil.which('magma'))
    identity = dict(package_id=package_id, input_sha256=sha(source), magma_sha256=sha(magma),
                    engine_commit=ENGINE, release_commit=RELEASE)
    (folder / 'input.magma').write_text('[*' + ',\n'.join(request(r) for r in rows) + '*]\n', encoding='ascii')
    started = time.monotonic()
    with (folder / 'magma.log').open('wb') as log:
        subprocess.run([str(magma), '-b', '-n', '-t', '1', f'inputs:={folder}/input.magma',
                        f'output:={folder}/output.jsonl', 'adapter.m'], cwd=ROOT,
                       stdin=subprocess.DEVNULL, stdout=log, stderr=subprocess.STDOUT, check=True)
    counts = Counter()
    with (folder / 'checked.jsonl').open('w', encoding='ascii') as out:
        for row, value in itertools.zip_longest(rows, lines(folder / 'output.jsonl')):
            require(row is not None and value is not None, 'delta row count')
            result = check_one(row, value)
            result['release_basis'] = {k: row[k] for k in ('basis', 'torsion_points', 'certification_method')}
            result['source'] = identity
            result['engine_commit'] = ENGINE
            counts[result['status']] += 1
            if result['status'] == 'unresolved':
                counts['reason:' + result['reason']] += 1
            out.write(json.dumps(result, separators=(',', ':')) + '\n')
    save(folder / 'receipt.json', dict(identity=identity, counts=counts,
        wall_seconds=time.monotonic()-started,
        files={p.name: sha(p) for p in folder.iterdir() if p.is_file()}))


def seal():
    verify_package()
    requests = {r['key']: r for r in lines(ROOT / 'input.jsonl')}
    checked = {}
    counts = Counter()
    receipts = {}
    for index in range(4):
        folder = ROOT / f'results-{index}'
        receipt = read(folder / 'receipt.json')
        require(receipt['identity']['engine_commit'] == ENGINE, 'wrong delta engine')
        for name, expected in receipt['files'].items():
            require(sha(folder / name) == expected, 'delta receipt changed: ' + name)
        receipts[folder.name] = sha(folder / 'receipt.json')
        for row in lines(folder / 'checked.jsonl'):
            key = row['key']
            require(key in requests and key not in checked, 'delta key coverage')
            require(check_one(requests[key], row) == row, 'independent recheck changed row')
            checked[key] = row
            counts[row['status']] += 1
            if row['status'] == 'unresolved':
                counts['reason:' + row['reason']] += 1
    require(checked.keys() == requests.keys(), 'incomplete delta')
    (ROOT / 'checked.jsonl').write_text(''.join(json.dumps(checked[k], separators=(',', ':')) + '\n'
                                              for k in sorted(checked, key=int)), encoding='ascii')
    save(ROOT / 'delta-verification.json', dict(counts=counts, checked_sha256=sha(ROOT / 'checked.jsonl'),
        receipts=receipts, engine_commit=ENGINE, release_commit=RELEASE,
        cpu_seconds=sum(float(r['cpu_seconds']) for r in checked.values()),
        unresolved=[dict(key=k, reason=r['reason']) for k, r in checked.items() if r['status'] == 'unresolved'],
        checks=['rank', 'Artin-Tate divided by row Sha', 'signature', 'integrality', 'evenness', 'basis congruence']))


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('command', choices=['select', 'worker', 'seal'])
    parser.add_argument('index', type=int, nargs='?')
    args = parser.parse_args()
    os.chdir(ROOT)
    if args.command == 'worker':
        require(args.index in range(4), 'invalid worker')
        worker(args.index)
    else:
        globals()[args.command]()
