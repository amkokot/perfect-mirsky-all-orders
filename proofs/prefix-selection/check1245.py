"""Frozen original residual checks for order 13 (2,13). No price tuning."""
import hashlib,sys,json,itertools
from pathlib import Path
assert __debug__
root=Path(__file__).resolve().parent
f=root/'guard1153.py'
assert hashlib.sha256(f.read_bytes()).hexdigest()=='94ed8ef10ff192086119da44ecd7c1104c554a422ee82f0e2c7ac37cc28335db'
data=json.loads((root/'old1245.json').read_text())
def pairs(a):return list(zip(a,a[1:]))
def key(b):return tuple(tuple(b[k]) for k in ('11','12','13'))
def check():
    allboxes=set()
    counts=[0,0,0,0]
    for u,x,y in itertools.product(pairs([625,765,875,1000]),pairs([390,475,555,625,710,825,1000]),pairs([0,100,210,345,500,650,790])):
        if x[0]>=u[1] or y[0]>=x[1]:continue
        if x[1]<=710 and u[1]<=765:counts[0]+=1
        elif x[1]<=625 and max(800,u[0])-x[1]>265:counts[1]+=1
        elif x[1]<=625 and y[1]<=210:counts[2]+=1
        else:allboxes.add((u,x,y));counts[3]+=1
    assert len(data)==len(allboxes)==51
    assert {key(b)for _,b,*_ in data}==allboxes
    assert len({i for i,*_ in data})==len(data)
    print("COVER",counts,sum(t[3]for t in data),flush=True)
def replay(index):
    sys.path.insert(0,str(root))
    import guard1153 as g
    assert Path(g.__file__).resolve()==f
    original,b,prices,ncalls,sha=data[index]
    g.kup=2000
    rows=[(800,609),(840,543),(820,490),(840,447),(820,409)]
    g.setup(13,(11,13,12,13,262),[(i,w,c,g.ceil(g.Q(1000*(1000000-w*w),(1000-c)**2))) for i,(w,c) in enumerate(rows,8)],negative=-750)
    L=[1000,976,948,925,898,877,851,829,805,785,625,390,0]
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
    assert g.adaptive(L,({11:265} if b["12"][1]<=625 else {}),0,min(790,g.limits.get(13,1000)))
    print('REPLAY',index,original,'verified',g.calls,'original calls',ncalls,flush=True)
if __name__=="__main__":
    check()
    if sys.argv[1:]==['cover']:sys.exit()
    for i in (map(int,sys.argv[1:]) if sys.argv[1:] else range(len(data))):replay(i)
