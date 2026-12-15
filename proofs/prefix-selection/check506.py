"""Audit provenance and set coverage of the order-16 diagonal and profile checks. Replay the individual drivers for proof."""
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

for d,e,l,u,name in [(4,13,492,591,'direct505'),(8,9,581,787,'direct498')]:
    pair=[16,d,e]
    initial=[r for r in read('below395') if r['pair']==pair]
    assert len(initial)==1
    assert sorted(initial[0]['residual'])==[[i,i+1,1024] for i in range(l,u)]
    data=read(name)
    assert len(data)==1
    r=data[0]
    assert r['pair']==pair and r['paid']==u-l and r['residual']==[]
    print("PASS",pair,u-l)
