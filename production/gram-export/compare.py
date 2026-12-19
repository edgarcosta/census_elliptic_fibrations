from collections import Counter
import gzip
import hashlib
import json
from pathlib import Path
import time

ROOT = Path(__file__).resolve().parent
OLD = ROOT/'old-ns-final'
NEW = ROOT/'delta/ns-final'
started = time.time()

def records(path):
    with gzip.open(path,'rt',encoding='ascii') as stream:
        yield from map(json.loads,stream)

def sha(path):
    with path.open('rb') as stream:
        return hashlib.file_digest(stream,'sha256').hexdigest()

def gram(row):
    return json.dumps({k:row[k] for k in ('rank','determinant','gram')},sort_keys=True,separators=(',',':'))

assert (OLD/'SHA256SUMS').read_bytes() == (ROOT/'old-SHA256SUMS').read_bytes()
for line in (ROOT/'old-SHA256SUMS').read_text().splitlines():
    digest,name=line.split()
    assert sha(OLD/name)==digest,name
old_manifest=json.loads((OLD/'collection.json').read_text())
new_manifest=json.loads((NEW/'collection.json').read_text())
assert old_manifest['release']['release_commit']=='204d1fd3a6c2788c91588d0cbe14e7f0a39af315'
assert new_manifest['release']['release_commit']=='d3915d54c6005bd59fdc4703b4babba810d09bf7'
old={r['key']:gram(r) for r in records(OLD/'grams-only.jsonl.gz')}
new_keys=set();changed=[];added=[]
for row in records(NEW/'grams-only.jsonl.gz'):
    key=row['key'];assert key not in new_keys;new_keys.add(key)
    if key in old:
        if old[key]!=gram(row): changed.append(key)
    else: added.append(key)
removed=sorted(old.keys()-new_keys,key=int)
old_missing={r['key']:r['reason'] for r in records(OLD/'without-exact-gram.jsonl.gz')}
new_missing={r['key']:r['reason'] for r in records(NEW/'without-exact-gram.jsonl.gz')}
transitions=Counter()
for key,reason in old_missing.items():
    if key in new_keys: transitions[reason+' -> exact']+=1
    else: transitions[reason+' -> '+new_missing[key]]+=1
changed_scalars=[]
for a,b in zip(records(OLD/'scalars.jsonl.gz'),records(NEW/'scalars.jsonl.gz'),strict=True):
    assert a['key']==b['key']
    if a!=b:
        assert b['abs_discriminant'] in a['discriminants']
        changed_scalars.append(a['key'])
old_sha={r['key'] for r in records(OLD/'sha-open-candidates.jsonl.gz')}
new_sha={r['key'] for r in records(NEW/'sha-open-candidates.jsonl.gz')}
report=dict(passed=not changed and not removed,old_release=old_manifest['release']['release_commit'],
 new_release=new_manifest['release']['release_commit'],old_counts=old_manifest['counts'],new_counts=new_manifest['counts'],
 exact_retained=len(old.keys() & new_keys),changed_grams=changed,exact_removed=removed,
 new_exact_keys=sorted(added,key=int),transitions=dict(transitions),changed_scalar_keys=changed_scalars,
 sha_open_removed=sorted(old_sha-new_sha,key=int),sha_open_added=sorted(new_sha-old_sha,key=int),
 old_table_hashes_verified=True,seconds=time.time()-started)
(ROOT/'comparison.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps({k:v for k,v in report.items() if not k.endswith('_keys') and k not in ('sha_open_removed','sha_open_added')}))
assert not changed, 'DECISION: A previously exact Gram matrix changed; inspect comparison.json.'
assert not removed, 'Previously exact rows lost their matrices.'
