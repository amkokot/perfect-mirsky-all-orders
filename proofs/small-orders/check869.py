"""Audit order 15 records, distinct from a replay of their proofs."""
import hashlib, json, math, runpy
from pathlib import Path
assert __debug__
root=Path(__file__).resolve().parent
def pairs(n):
    return {(d,e) for d in range(2,n)for e in range(max(n+1-d,d+1),n+1) if math.gcd(d,e)==1}
def inherited(n):
    return {(d,e)for d,e in pairs(n+1)&pairs(n) if (n+1)%d}
direct={(2,15),(3,13),(4,13),(4,15),(5,11),(7,9),(8,9),(8,11),(8,13),(8,15)}
assert len(pairs(15))==35 and len(inherited(15))==25 and pairs(15)-inherited(15)==direct
assert len(pairs(14))==31 and len(inherited(14))==22
assert inherited(14)&direct=={(4,13),(7,9),(8,9),(8,11),(8,13)}
assert pairs(14)-inherited(14)=={(2,13),(3,13),(3,14),(4,11),(5,11),(5,12),(5,13),(5,14),(7,8)}
for i in [768,792,822]:
    runpy.run_path(str(root/f'check{i}.py'),run_name='__main__')
def audit(file,tests):
    data=json.loads((root/f'records{file}.json').read_text())
    for name,indices in tests.items():
        pin=hashlib.sha256((root/f'guard{name}.py').read_bytes()).hexdigest()
        rows=[r for r in data if r['sha256']==pin]
        assert sorted(r['shard'] for r in rows)==list(indices)
        for r in rows:
            assert r['exit_code']==0 and r['paid'] and r['output'].startswith('PASS ')
            if name==819:
                assert r['output']==r['passes'][-1] and len(r['passes'])==1+(r['shard']<5)
                assert all(x.startswith('PASS ') for x in r['passes'])
    assert len(data)==sum(map(len,tests.values()))
    print('indexed records',file,len(data))
    return data
audit(826,{733:[0,3,4,5,6,7,8,9],779:range(4),746:range(1,4)})
audit(844,{785:range(1,6),801:range(7),793:range(1,5)})
audit(860,{819:range(7)})
last=audit(869,{857:range(8)})
edges=[0,265,360,440,510,570,630,700,756]
for r in last:
    i=r['shard']
    assert list(map(int,r['output'].split()[1:3]))==edges[i:i+2]
assert sum(int(r['output'].split()[-1])for r in last)==69745
print('PASS on records')
