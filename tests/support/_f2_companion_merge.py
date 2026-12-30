import copy
import csv
import gzip
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[2]


def write_json(path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    text = ''.join(json.dumps(row) + '\n' for row in rows)
    if path.suffix == '.gz':
        path.write_bytes(gzip.compress(text.encode('ascii'), mtime=0))
    else:
        path.write_text(text, encoding='ascii')


def test_companion_merge():
    scratch = ROOT / 'artifacts'
    scratch.mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory(dir=scratch) as directory:
        root = Path(directory)
        data = root / 'data/f2'
        evidence = data / 'evidence/certificates.jsonl.gz'
        write_json(evidence, [{'key': 1, 'certificate': 'fixture'}])
        ref = dict(path='data/f2/evidence/certificates.jsonl.gz',
                   sha256=hashlib.sha256(evidence.read_bytes()).hexdigest(), selector={'line': 1})
        lattice = dict(schema_version=1, key=1, rank=2, regulator='12', lattice_status='unique',
                       survivors=[dict(gram_upper=['4', '2', '4'], subgroup_embeddings=[
                           dict(matrix=[[2, 0]], saturation_index=2)])],
                       constraints=dict(pairing_denominator=1, subgroup_gram_upper=['16'],
                                        height_bounds=[dict(value='4', strict=False, outside='subgroup')],
                                        search_bound=4),
                       certification_method='binary-completion-v1', certificate_refs=[ref])
        retained = dict(schema_version=1, key=1, order=1, disposition='retained', reasons=[],
                        starting_candidates=[1, 4], starting_set_derivation=dict(
                            rule='square-divisors-br-disc', version=1,
                            inputs={'br_disc': 12, 'sha_reg': '12'}, evidence_refs=[ref]))
        excluded = dict(schema_version=1, key=1, order=4, disposition='excluded', reasons=[dict(
            method='height-constraint', parameters={'lower_bound': '4'}, evidence_refs=[ref])])
        claims = dict(mw_lattice=dict(status='exact', value=lattice),
                      sha_candidates=dict(status='exact', value=[retained, excluded]))
        addition = dict(schema='census-refinement', schema_version=1, q=2,
                        key='99', release_key=1, claims=claims)
        prefix = b'{ "key": "99", "claims": {"mw_basis": {"status": "unresolved"}} }\n'
        prior = root / 'prior.jsonl.gz'
        prior.write_bytes(gzip.compress(prefix, mtime=0))
        append = root / 'append.jsonl'
        write_json(append, [addition])
        accepted = root / 'accepted.jsonl.gz'
        for name, rows in {
            'arithmetic.csv.gz': [dict(key=1, sha_reg=12, sha_order=1, regulator=12)],
            'fibrations.csv.gz': [dict(key=1, L_function_id=1, P2_id=1)],
            'l-polynomials.csv.gz': [dict(L_function_id=1, analytic_rank=2)],
            'p2-polynomials.csv.gz': [dict(P2_id=1, br_disc=12)],
        }.items():
            with gzip.open(data / name, 'wt', encoding='ascii', newline='') as stream:
                writer = csv.DictWriter(stream, rows[0].keys())
                writer.writeheader()
                writer.writerows(rows)
        mw = dict(key=1, basis_status='open', gram_upper=None)
        write_json(data / 'mw-00.jsonl.gz', [mw])
        originals = {p: p.read_bytes() for p in data.glob('*.gz')}
        command = [sys.executable, '-I', str(ROOT / 'production/f2_companions.py'),
                   '--data', str(data), '--refinements', str(prior), '--append', str(append),
                   '--output-refinements', str(accepted)]
        result = subprocess.run(command, text=True, capture_output=True)
        assert result.returncode == 0, result.stdout + result.stderr
        assert gzip.decompress(accepted.read_bytes()) == prefix + append.read_bytes()
        assert all(p.read_bytes() == content for p, content in originals.items())
        names = ['mw-lattice.jsonl.gz', 'sha-candidates.jsonl.gz']
        generated = {name: (data / name).read_bytes() for name in names}
        assert json.loads(gzip.decompress(generated[names[0]])) == lattice
        assert [r['order'] for r in map(json.loads, gzip.decompress(generated[names[1]]).splitlines())] == [1, 4]
        subprocess.run(command, check=True, capture_output=True)
        assert all((data / name).read_bytes() == content for name, content in generated.items())
        broken = copy.deepcopy(addition)
        broken['claims']['sha_candidates']['value'][1]['reasons'] = []
        write_json(append, [broken])
        result = subprocess.run(command, text=True, capture_output=True)
        assert result.returncode != 0 and 'exclusion evidence' in result.stderr, result.stderr
        assert all((data / name).read_bytes() == content for name, content in generated.items())
        write_json(append, [addition])
        mw.update(basis_status='certified', gram_upper=['12', '-6', '4'])
        write_json(data / 'mw-00.jsonl.gz', [mw])
        subprocess.run(command, check=True, capture_output=True)
        assert all(gzip.decompress((data / name).read_bytes()) == b'' for name in names)
        assert gzip.decompress(accepted.read_bytes()) == prefix + append.read_bytes()
        mw['gram_upper'] = ['2', '0', '6']
        write_json(data / 'mw-00.jsonl.gz', [mw])
        result = subprocess.run(command, text=True, capture_output=True)
        assert result.returncode != 0 and 'basis outside survivors' in result.stderr, result.stderr


if __name__ == '__main__':
    test_companion_merge()
