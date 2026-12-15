"""Order 13 (7,9) after SHORTER-PROFILES and FOUR-SHORTER."""
from pathlib import Path
import sys,json,hashlib,itertools,collections
assert __debug__
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root))
def get(path):return json.loads((root/path).read_bytes())
out,data=get('cover1262.json')
pins={k:('test' if j==1248 else 'cell')+f'{j}-{k}.json'for j,k in [(1248,183),(1248,211),(1258,214),(1258,325),(1260,330),(1261,281),(1261,334)]}
def pairs(a):return list(zip(a,a[1:]))
def check():
    grid=set()
    for u,x,z in itertools.product(pairs([590,700,780,870,1000]),pairs([0,155,260,365,420,475,535,595,645]),pairs([0,70,145,205,260,345,390,435])):
        if x[1]<=475:
            if z[0]>=345 or (x[1]<=365 and z[0]>=260):continue
        elif z[1]<=145:continue
        if z[0]>=x[1] or x[0]>=u[1]:continue
        grid.add((u,x,z))
    seen=[];how=collections.Counter()
    def visit(b,t):
        if type(t)==int:
            assert 0<=t<len(data)
            j,i,B,p,n,h=data[t]
            assert B==b and j==1219+len(b)-1
            assert len(p)<340 and all(len(w)==42 and all(type(a)==int for a in w)for w in p)
            seen.append(t);how[j]+=1
        elif t=='tie':
            assert any(b['9'][0]>=z and b['10'][1]<=x for z,x in [(700,420),(780,475),(870,595)])
            how['stride']+=1
        elif type(t)==str:
            assert t.startswith('pin')
            k=int(t[3:]);i,h,box,_=get(pins[k])
            assert k==i and h<=max(646,b['9'][0]) and len(box)==4
            assert all(v[0]<=b[str(l)][0]<=b[str(l)][1]<=v[1] for l,v in enumerate(box,10))
            how['pins']+=1
        else:
            assert len(b)in (3,4)
            axis,l,r=('11',b['12'][0],b['10'][1]) if len(b)==3 else ('13',0,b['12'][1])
            for (a,c),sub in t:
                assert a==l<c<=r;l=c
                visit({**b,axis:[a,c]},sub)
            assert l==r
    for b,t in out:
        assert set(b)=={'9','10','12'}
        grid.remove(tuple(tuple(b[k])for k in ('9','10','12')))
        visit(b,t)
    assert not grid and sorted(seen)==list(range(len(data)))
    print('COVER',len(out),how,len(data),sum(t[4]for t in data),flush=True)
def replay(index):
    source=root/'guard1223.py'
    assert hashlib.sha256(source.read_bytes()).hexdigest()=='f06d8d44cd12aaec4593575687857106ae6961b9f324bde516f25070555b2d2e'
    import guard1223 as g
    assert Path(g.__file__).resolve()==source
    j,i,b,p,n,h=data[index]
    g.kup=2000
    rows=[(800,609),(800,543),(820,490),(780,485),(820,409)]
    g.setup(13,(7,7,9,7,350),[(k,w,c,g.ceil(g.Q(1000*(1000000-w*w),(1000-c)**2))) for k,(w,c)in enumerate(rows,8)],negative=-750)
    L=[1000,980,960,940,920,900,795,795,590,0,0,0,0]
    for k,(a,c) in b.items():
        k=int(k)
        for t in range(k):L[t]=max(L[t],a)
        for t in range(k,14):g.limits[t]=min(g.limits.get(t,1000),c)
    caps={7:215,8:205}
    if j>1221:
        for k in sorted(caps):L[k]=max(L[k],L[k-1]-caps[k])
    for k in range(2,13):
        gap=L[k-1]-g.limits.get(k+1,1000)
        if gap>0:g.drops[k]=gap
    g.warm=list(p)
    def exhausted(x):raise RuntimeError('No frozen proposal left')
    g.tune=exhausted
    assert g.adaptive(L,caps,0,min(790,g.limits.get(13,1000)))
    print('REPLAY',index,j,i,g.calls,n,flush=True)
if __name__=='__main__':
    check()
    if sys.argv[1:]==['cover']:sys.exit()
    if sys.argv[1:2]==['pins']:
        import check1248
        for f in pins.values():check1248.check(root/f,sys.argv[2])
        sys.exit()
    for i in (map(int,sys.argv[1:]) if sys.argv[1:] else range(len(data))):replay(i)
