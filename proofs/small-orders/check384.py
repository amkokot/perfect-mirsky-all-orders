"""Audit provenance and set coverage of the completed two order-17 checks. Replay the individual drivers for proof."""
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
    assert not todo
cover(7,11,[('seven350',490,614,4),('rem355',556,614,6),('rem369',571,598,6),('rem381',587,589,2)])
cover(9,13,[('thirteen356',327,438,9),('rem378',390,430,8)])
print("PASS")
