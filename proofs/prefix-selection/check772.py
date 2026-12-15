"""Audit provenance and set coverage of the order-16 nested angle checks. Replay the individual drivers for proof."""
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


pair=[16,7,10]
initial=[r for r in read('below395') if r['pair']==pair]
assert len(initial)==1
todo=set(range(456,722))
assert sorted(initial[0]['residual'])==[[i,i+1,1024] for i in sorted(todo)]
def apply(name,start,end,stride,count,todo):
    records=read(name)
    assert sorted(r['part'] for r in records)==list(range(count))
    work=set()
    for r in records:
        assert r['pair']==pair
        domain={(i,min(i+stride,end),1024) for i in range(start+stride*r['part'],end,stride*count)}
        unpaid=set(tuple(s) for s in r['residual'])
        assert len(unpaid)==len(r['residual']) and unpaid<=domain and len(domain)==len(unpaid)+r['paid']
        for i,j,_ in domain:
            assert not (work & set(range(i,j)))
            work.update(range(i,j))
            if (i,j,1024) not in unpaid:todo.difference_update(range(i,j))
    assert work==set(range(start,end))
    print(name,len(todo),min(todo,default=None),max(todo,default=None))
apply('step563',456,722,4,16,todo)
assert todo==set(range(604,632))
print('PASS 238/266 through step563')

apply('ten678',604,644,4,10,todo)
assert not todo
print('PASS 266/266')
