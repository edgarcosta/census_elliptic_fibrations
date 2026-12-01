import csv
import gzip
import json
from pathlib import Path
import subprocess
import sys
import tempfile


ROOT = Path(__file__).resolve().parents[2]


def test_transported_basis_and_exclusion():
    scratch = ROOT / 'build/test-tmp'
    scratch.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=scratch) as directory:
        folder = Path(directory)
        base = folder / 'base'
        base.mkdir()
        open_row = dict(basis_status='open', basis=None, gram_upper=None, torsion_points=[[]],
                        search_bound=5, certification_method=None)
        unchanged = dict(key=4194432, basis_status='certified', basis=[], gram_upper=[],
                         torsion_points=[[]], search_bound=None, certification_method='rank_zero')
        rows = [unchanged, dict(key=10027172, **open_row), dict(key=113279240, **open_row)]
        with gzip.open(base / 'mw-00.jsonl.gz', 'wt') as stream:
            stream.writelines(json.dumps(row)+'\n' for row in rows)
        fields = ['key', 'sha_reg', 'sha_candidates', 'sha_order', 'regulator', 'split_method']
        with gzip.open(base / 'arithmetic.csv.gz', 'wt', newline='') as stream:
            writer = csv.writer(stream, lineterminator='\n')
            writer.writerow(fields)
            writer.writerows([[4194432, 1, '1', '1', '1', 'constraints'],
                              [10027172, 88, '1 4', '', '', ''], [113279240, 32, '1 4', '', '', '']])
        mapping = folder / 'mapping.csv'
        mapping.write_text('our_key,upstream_key,M,p,w,n_smooth_min\n'
                           '10027396,10027172,0,0,16,1\n113499584,113279240,3,2,8,1\n')
        claims = [dict(key='113499584', claims=dict(mw_basis=dict(status='exact',
                      method='external-f2-magma-audit-v1', value=dict(
                          basis=[['7760537074', '339739973', '1150174657924', '7942788288791']],
                          gram=dict(dimension=1, upper=['32']), regulator='32', torsion_points=[[]])))),
                  dict(key='10027396', kind='decided-by-exclusion-generator-open', claims=dict(
                      mw_basis=dict(status='unresolved', value=None, method='rank-one-exclusion-generator-open-v1'),
                      regulator=dict(value='88'), sha_order=dict(value='1')))]
        refinements = folder / 'refinements.jsonl'
        refinements.write_text(''.join(json.dumps(row)+'\n' for row in claims))
        output = folder / 'output'
        result = subprocess.run([sys.executable, '-I', str(ROOT / 'production/merge_f2_release.py'),
                                 '--base', str(base), '--output', str(output), '--mapping', str(mapping),
                                 '--refinements', str(refinements), '--summary', str(folder / 'summary.json')],
                                capture_output=True, text=True)
        assert result.returncode == 0, result.stdout + result.stderr
        with gzip.open(output / 'mw-00.jsonl.gz', 'rt') as stream:
            merged = [json.loads(raw) for raw in stream]
        assert merged[0] == unchanged
        assert merged[1] == dict(rows[1], kind='decided-by-exclusion-generator-open')
        assert merged[2]['basis'] == [['5507870682', '67441989', '558676668221544', '606664546135']]
        assert merged[2]['basis_status'] == 'certified' and merged[2]['gram_upper'] == ['32']
        with gzip.open(output / 'arithmetic.csv.gz', 'rt') as stream:
            arithmetic = list(csv.DictReader(stream))
        assert [row['sha_order'] for row in arithmetic] == ['1', '1', '1']
        assert arithmetic[1]['split_method'] == 'rank-one-exclusion-generator-open-v1'
        assert arithmetic[2]['split_method'] == 'basis'
        summary = json.loads((folder / 'summary.json').read_text())
        assert summary['certified_by_basis'] == 2 and summary['decided_by_exclusion'] == 1
        assert summary['splits_decided'] == 2 and summary['splits_remaining'] == 0
        rows[2]['kind'] = 'decided-by-exclusion-generator-open'
        with gzip.open(base / 'mw-00.jsonl.gz', 'wt') as stream:
            stream.writelines(json.dumps(row)+'\n' for row in rows)
        arithmetic[2].update(sha_order='1', regulator='32', sha_candidates='1',
                             split_method='rank-one-exclusion-generator-open-v1')
        with gzip.open(base / 'arithmetic.csv.gz', 'wt', newline='') as stream:
            writer = csv.DictWriter(stream, fields, lineterminator='\n')
            writer.writeheader()
            writer.writerows(arithmetic)
        refinements.write_text(json.dumps(claims[0])+'\n')
        promotion = subprocess.run(result.args, capture_output=True, text=True)
        assert promotion.returncode == 0, promotion.stdout + promotion.stderr
        with gzip.open(output / 'mw-00.jsonl.gz', 'rt') as stream:
            promoted = [json.loads(raw) for raw in stream][-1]
        assert promoted['basis_status'] == 'certified' and 'kind' not in promoted
        summary = json.loads((folder / 'summary.json').read_text())
        assert summary['decided_by_exclusion'] == 0


if __name__ == '__main__':
    test_transported_basis_and_exclusion()
