"""Audit provenance and set coverage of the order-15 level-two checks. Replay the individual drivers for proof."""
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




data=read('eight697','-two')
assert len(data)==8
for pair in [[15,8,13],[15,8,15]]:
    selected=[r for r in data if r['pair']==pair]
    assert sorted(r['part'] for r in selected)==list(range(4))
    assert all(not r['residual'] and r['paid']>0 for r in selected)
    print(pair,sum(r['paid'] for r in selected),'PASS')

for name,pairs in [('both767',[[15,4,13],[15,4,15]]),('five778',[[15,5,11]])]:
    data=read(name)
    assert sorted(r['pair'] for r in data)==pairs
    assert all(not r['residual'] and r['paid']>0 for r in data)
    print(name,sum(r['paid'] for r in data),'PASS')
