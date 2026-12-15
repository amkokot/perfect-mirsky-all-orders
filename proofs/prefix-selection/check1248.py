"""Reconstruct every price cell. Detached from the floating search."""
from pathlib import Path
import json,itertools,subprocess,sys
assert __debug__
def trim(box):
    L=[a for a,b in box];U=[b for a,b in box]
    for i in range(3):L[2-i]=max(L[2-i],L[3-i]);U[i+1]=min(U[i+1],U[i])
    assert len(L)==4 and all(l<=u for l,u in zip(L,U))
    return list(zip(L,U))
def vertices(box):
    bounds=sorted({x for pair in box for x in pair},reverse=True)
    for t in itertools.combinations_with_replacement(bounds,4):
        if not all(a<=v<=b for v,(a,b)in zip(t,box)):continue
        if all(any(v in box[i]for i in range(4) if t[i]==v)for v in set(t)):yield t
def visit(h,box,a,b,t):
    if len(t)==3:
        i,t1,t2=t
        assert type(i)==int and 0<=i<=4
        if i==4:
            m=(a+b)//2
            assert a<m<b
            yield from visit(h,box,a,m,t1)
            yield from visit(h,box,m,b,t2)
        else:
            l,r=box[i];m=(l+r)//2;assert l<m<r
            for g,y in zip([(l,m),(m,r)],[t1,t2]):yield from visit(h,trim(box[:i]+[g]+box[i+1:]),a,b,y)
        return
    assert len(t)==9 and all(type(v)==int for v in t)
    data=[]
    for X in vertices(box):
        x,y,z,w=(v*10**6 for v in X)
        v=max(y+(y*(b-a)**2+6999999)//7000000,(8000000*y-1)//(8000000-(b-a)**2)+1)
        assert v*(8000000-(b-a)**2)>=8000000*y
        for r,p in [(y,2*a),(y,2*b),(v,a+b)]:data.append([x,r,z,w,p*500000])
    assert data
    yield [[h,len(data),*t],*data]
def check(file,exe,sector=7):
    i,h,box,out=json.loads(Path(file).read_text())
    start=0;cells=[]
    for a,b,tree in sorted(out):
        assert a==start<b<=6284;start=b
        cells.extend(visit(h,trim(box),a,b,tree))
    assert start==6284
    s=f"{sector} {len(cells)}\n"+''.join(' '.join(map(str,row))+'\n'for c in cells for row in c)
    r=subprocess.check_output([exe],input=s,text=True)
    print(i,h,box,r.strip(),flush=True)
if __name__=="__main__":
    for f in sys.argv[2:]:check(f,sys.argv[1])
