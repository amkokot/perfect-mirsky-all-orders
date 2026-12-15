"""Join five profile exports. Input is concatenated output or paths to complete logs."""
import hashlib,json,sys
from pathlib import Path
assert __debug__
bins=[(0,4),(5,9),(10,13),(14,15),(16,16)]
def join(lines):
    stamps=[hashlib.sha256(Path(p).read_bytes()).hexdigest() for p in ('profiles37.cpp','profiles37.py')]
    records=[]
    data={}
    for l in lines:
        if l.startswith('receipt '):
            r=json.loads(l[8:])
            assert r['pin']==stamps and r['paid']==490 and r['residual']==[]
            records.append(r['pair'])
        if l.startswith('BOX '):
            v=l.split()
            assert len(v)==35 and v[25]=='C' and v[2]=='12'
            b,r=divmod(int(v[3])-1633096,37)
            key=int(v[1]),b
            assert not r and 450<=key[0]<520 and 0<=b<=16 and key not in data
            data[key]=list(map(int,v[4:25]+v[26:]))
    assert sorted(records)==[[21,11,12,t,t+14,10,10] for t in range(450,520,14)]
    assert len(data)==893
    for lo,hi in bins:
        block=[v for (_,b),v in data.items() if lo<=b<=hi]
        cols=list(zip(*block))
        print(lo,hi,*[min(x) for x in cols[:21]],*[max(x) for x in cols[21:]])
if __name__=='__main__':
    join((l for p in sys.argv[1:] for l in Path(p).read_text().splitlines()) if sys.argv[1:] else sys.stdin)
