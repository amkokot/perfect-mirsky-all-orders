"""Partial order 13 (5,9) ledger. Leaves 17 OPEN cells."""
from pathlib import Path
import sys,json,hashlib,itertools,collections
assert __debug__
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root))
def get(path):return json.loads((root/path).read_bytes())
out,data=get('cover1268.json')
def pairs(a):return list(zip(a,a[1:]))
todo={}
def check():
    grid=set()
    for u,x,z in itertools.product(pairs([765,850,935,1000]),pairs([222,360,490,620,740,860,1000]),pairs([0,100,210,345,500,650,790])):
        if z[0]>=x[1] or x[0]>=u[1]:continue
        grid.add((u,x,z))
    seen=[];how=collections.Counter()
    def visit(b,t):
        if type(t)==int:
            assert 0<=t<len(data)
            j,i,B,p,n,h=data[t]
            assert B==b and j==1218+len(b)
            assert len(p)<340 and all(len(w)==42 and all(type(a)==int for a in w)for w in p)
            seen.append(t);how[j]+=1
        elif t=='stride':
            assert any(b['9'][0]>=z and b['10'][1]<=x for z,x in [(765,500),(850,620),(935,710)])
            how['stride']+=1
        elif t=='ten':
            assert b['10'][0]>=620 and all(b[k][1]<=h for k,h in [('11',475),('12',420),('13',345)])
            how['ten']+=1
        elif type(t)==str:
            assert t.startswith('open') and len(b)==5
            k=int(t[4:]);assert k not in todo
            assert b['9']==[765,850] and b['10']==[490,620]
            todo[k]=b
            how['OPEN']+=1
        else:
            assert len(b)in (3,4)
            axis,l,r=('11',b['13'][0],b['10'][1]) if len(b)==3 else ('12',b['13'][0],b['11'][1])
            for (a,c),sub in t:
                assert a==l<c<=r;l=c
                visit({**b,axis:[a,c]},sub)
            assert l==r
    for b,t in out:
        assert set(b)=={'9','10','13'}
        grid.remove(tuple(tuple(b[k])for k in ('9','10','13')))
        visit(b,t)
    assert not grid and sorted(seen)==list(range(len(data)))
    assert sorted(todo)==[36,37,38,48,78,80,82,86,88,94,101,116,134,138,146,150,167]
    print('PARTIAL',len(out),how,len(data),sum(t[4]for t in data),flush=True)
def replay(index):
    source=root/'guard1223.py'
    assert hashlib.sha256(source.read_bytes()).hexdigest()=='f06d8d44cd12aaec4593575687857106ae6961b9f324bde516f25070555b2d2e'
    import guard1223 as g
    assert Path(g.__file__).resolve()==source
    j,i,b,p,n,h=data[index]
    g.kup=2000
    rows=[(800,609),(820,547),(800,490),(800,446),(820,409)]
    g.setup(13,(3,5,9,10,350),[(k,w,c,g.ceil(g.Q(1000*(1000000-w*w),(1000-c)**2))) for k,(w,c)in enumerate(rows,8)],negative=-750)
    L=[1000,977,955,933,910,765,765,765,765,222,0,0,0]
    for k,(a,c) in b.items():
        k=int(k)
        for t in range(k):L[t]=max(L[t],a)
        for t in range(k,14):g.limits[t]=min(g.limits.get(t,1000),c)
    caps={9:543}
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
    if sys.argv[1:]==['open']:
        for k,b in sorted(todo.items()):print(k,b)
        sys.exit()
    for i in (map(int,sys.argv[1:]) if sys.argv[1:] else range(len(data))):replay(i)
