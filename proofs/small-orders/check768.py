"""Audit provenance and set coverage of the order-15 level-three checks. Replay the individual drivers for proof."""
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



for name,pair in [('odd645',[15,2,15]),('three661',[15,3,13])]:
    data=read(name)
    assert sorted(r['part'] for r in data)==list(range(8))
    assert all(r['pair']==pair and not r['residual'] and r['paid']>0 for r in data)
    print(name,sum(r['paid'] for r in data),'PASS')
