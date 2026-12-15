"""Frozen original residual checks for order 13 (3,11). No price tuning."""
import hashlib,sys,json,itertools
from pathlib import Path
assert __debug__
root=Path(__file__).resolve().parent
f=root/'guard1153.py'
assert hashlib.sha256(f.read_bytes()).hexdigest()=='94ed8ef10ff192086119da44ecd7c1104c554a422ee82f0e2c7ac37cc28335db'
data=json.loads((root/'prices1243.json').read_text())
def pairs(a):return list(zip(a,a[1:]))
def key(b):return tuple(tuple(b[k]) for k in ('11','12','13'))
def check():
    allboxes=set()
    counts=[0,0,0]
    for u,x,y in itertools.product(pairs([710,805,890,1000]),pairs([235,350,490,625,740,860,1000]),pairs([0,100,210,345,500,650,790])):
        if x[0]>=u[1] or y[0]>=x[1]:continue
        if x[1]<=490 and y[1]<=210:counts[0]+=1
        elif u[0]-x[1]>446:counts[1]+=1
        else:allboxes.add((u,x,y));counts[2]+=1
    assert len(data)==len(allboxes)==71 and sum(counts)==87
    assert {key(b)for _,b,*_ in data}==allboxes
    assert len({i for i,*_ in data})==len(data)
    print("COVER",counts,sum(t[3]for t in data),flush=True)
def replay(index):
    sys.path.insert(0,str(root))
    import guard1153 as g
    assert Path(g.__file__).resolve()==f
    original,b,prices,ncalls,sha=data[index]
    g.kup=2000
    rows=[(800,609),(800,543),(800,490),(800,459),(800,409)]
    g.setup(13,(7,9,11,12,286),[(i,w,c,g.ceil(g.Q(1000*(1000000-w*w),(1000-c)**2))) for i,(w,c) in enumerate(rows,8)],negative=-750)
    L=[1000,977,955,932,911,890,870,850,827,710,710,235,0]
    for k,(a,c) in b.items():
        i=int(k)
        for t in range(i):L[t]=max(L[t],a)
        for t in range(i,14):g.limits[t]=min(g.limits.get(t,1000),c)
    for i in range(2,13):
        gap=L[i-1]-g.limits.get(i+1,1000)
        if gap>0:g.drops[i]=gap
    assert all(len(seq)==42 and all(type(x)==int for x in seq)for seq in prices)
    proposals=iter(prices)
    g.tune=lambda x:(1,next(proposals))
    assert g.adaptive(L,{11:475},0,min(790,g.limits.get(13,1000)))
    print('REPLAY',index,original,'verified',g.calls,'original calls',ncalls,flush=True)
if __name__=="__main__":
    check()
    if sys.argv[1:]==['cover']:sys.exit()
    for i in (map(int,sys.argv[1:]) if sys.argv[1:] else range(len(data))):replay(i)
