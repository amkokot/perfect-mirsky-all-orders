"""Order 13 residual cover, replay with python3 -I -B push1236.py INDEX."""
import sys,itertools,json
from pathlib import Path
assert __debug__
def solve(j,box,check=False):
    sys.path.insert(0,str(Path(__file__).resolve().parent))
    import guard1236 as g
    g.kup=2000
    if not check:g.warm=[]
    sides=[(11,13,12,13,262),(7,9,11,12,286),(3,5,9,10,350),(7,7,9,7,350)][j]
    rows=[[(800,609),(840,543),(820,490),(840,447),(820,409)],[(800,609),(800,543),(800,490),(800,459),(800,409)],[(800,609),(820,547),(800,490),(800,446),(820,409)],[(800,609),(800,543),(820,490),(780,485),(820,409)]][j]
    g.setup(13,sides,[(i,w,c,g.ceil(g.Q(1000*(1000000-w*w),(1000-c)**2))) for i,(w,c) in enumerate(rows,8)],negative=-750)
    L=[[1000,976,948,925,898,877,851,829,805,785,625,390,0],
       [1000,977,955,932,911,890,870,850,827,782,765,319,0],
       [1000,977,955,933,910,765,765,765,765,222,0,0,0],
       [1000,980,960,940,920,900,795,795,590,0,0,0,0]][j]
    caps=[{}, {11:475}, {9:543}, {7:215,8:205}][j]
    if j==0 and box[12][1]<=625:caps[11]=265
    for i,(a,b) in box.items():
        for k in range(i):L[k]=max(L[k],a)
        for k in range(i,14):g.limits[k]=min(g.limits.get(k,1000),b)
    assert j==1
    for k in range(1,4 if g.limits[11]<=801 else 3):
        for t in range(3):
            f=(1+g.Q(379,1000)**2)**k/g.Q(9784,10000)**(2*t)
            rank=10-3*(k-1)-t
            a=g.limits[11]
            ceil=next(u for u in range(a,1300)if u*u>=f*a*a)
            for i in range(rank,14):g.limits[i]=min(g.limits.get(i,1000),ceil)
    if j==1 and L[10]>=720:caps[11]=446
    for i in sorted(caps):
        L[i]=max(L[i],L[i-1]-caps[i])
        if L[i]>g.limits.get(i+1,1000):
            print("PASS gap",i,L[i],g.limits[i+1],flush=True)
            return True
    for i in range(2,13):
        gap=L[i-1]-g.limits.get(i+1,1000)
        if gap>0:g.drops[i]=gap
    if check:return g.data(L,caps)
    return g.adaptive(L,caps,0,min(790,g.limits.get(13,1000)))
if __name__=="__main__":
    M=json.loads(Path('boxes1236.json').read_text())
    i=int(sys.argv[1])
    j,b,parent,status=M[i]
    print(i,j,b,flush=True)
    solve(j,{int(k):tuple(v) for k,v in b.items()})
