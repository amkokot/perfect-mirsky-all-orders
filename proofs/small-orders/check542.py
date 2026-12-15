"""Audit provenance and set coverage of the order-17 profile and partial exit checks. Replay the individual drivers for proof."""
import hashlib
import json
from pathlib import Path
assert __debug__
root=Path(__file__).resolve().parent
def read(name,tag=''):
    def pin(ext):return hashlib.sha256((root/(name+ext)).read_bytes()).hexdigest()
    pins=[pin('.cpp'),pin('.py')]
    data=[json.loads(line[8:]) for line in (root/(name+tag+'-receipts.txt')).read_text().splitlines() if line.startswith("receipt ")]
    assert data and all(r['pin']==pins for r in data)
    return data

def cover(d,e,work):
    pair=[17,d,e]
    initial=[r for r in read('wing312','-last') if r['pair']==pair]
    assert len(initial)==1
    todo={v[0] for v in initial[0]['residual']}
    assert sorted(initial[0]['residual'])==[[i,i+1,1024] for i in sorted(todo)]
    assert todo==set(range(*work[0][1:3]))
    for name,l,u,k in work:
        records=read(name)
        assert sorted(r['part'] for r in records)==list(range(k))
        for r in records:
            assert r['pair']==pair
            domain=set(range(l+r['part'],u,k))
            unpaid={v[0] for v in r['residual']}
            assert sorted(r['residual'])==[[i,i+1,1024] for i in sorted(unpaid)]
            assert unpaid<=domain and len(domain)==len(unpaid)+r['paid']
            todo-=domain-unpaid
        print(name,len(todo),min(todo,default=None),max(todo,default=None))
    return todo
todo=cover(9,11,[('pair400',274,488,14),('upper421',467,488,7),('lower422',383,407,8),('middle429',407,431,12)])
assert todo==set(range(431,486))
data=read("wide431")
assert sorted(r['part'] for r in data)==list(range(15))
for r in data:
    assert r['pair']==[17,9,11]
    i=431+4*r["part"]
    assert i<488 and r['paid']==1 and r['residual']==[]
    todo-=set(range(i,min(i+4,488)))
assert not todo
print("PASS (9,11) complete")
