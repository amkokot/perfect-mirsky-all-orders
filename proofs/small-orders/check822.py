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





pair=[15,8,11]
data=read('eight697','-three')
assert sorted(r['part'] for r in data)==[0,2,3]
assert all(r['pair']==pair and not r['residual'] and r['paid']>0 for r in data)
part,=read('direct821')
assert part['pair']==pair and not part['residual'] and part['paid']==257
pieces=[(2*i,2*i+2) for i in range(256,512) if i!=412]+[(824,825),(825,826)]
assert sorted(i for a,b in pieces for i in range(a,b))==list(range(512,1024))
print('conditional coverage',sum(r['paid'] for r in data)+part['paid'])
for name,pair,paid in [('direct750',[15,8,9],460),('direct793',[15,7,9],299)]:
    r,=read(name)
    assert r['pair']==pair and not r['residual'] and r['paid']==paid
print('PASS on angular records only')
