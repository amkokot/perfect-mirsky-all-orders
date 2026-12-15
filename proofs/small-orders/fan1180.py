"""An invariant polygon with at most five large labels. Integer verification."""
import numpy as np
from itertools import combinations
assert __debug__
W=50400
F=10**8
P=3141592653589793
# Taylor through degree 16 on [0,pi/2].
def cosine(i):
    i=abs((i+W//2)%W-W//2)
    if i>W//4:return -cosine(W//2-i)
    d=W*10**15
    a=(2*P*i)**2
    b=d*d
    p=1
    v=1
    for j in range(8,0,-1):
        v*=b*(2*j)*(2*j-1)
        p=v-a*p
    return p*F//v
tab=np.array([cosine(i) for i in range(W//2+1)],dtype=np.int64)
assert (np.diff(tab)<=0).all()
def dist(x):return abs((x+W//2)%W-W//2)
def hi(x):return tab[dist(x)]+2
def lo(x):return tab[dist(x)]-2
def width(q):
    # Strictly beyond the last angular tick still possible.
    return np.searchsorted(-tab,2-q,side="right")
def certify(e,step,T,fifth,verbose=False):
    a,s={7:(2,1),8:(2,-1),9:(1,1)}[e]
    D=W//5
    R=W//(5*e)
    assert 5*e*R==W
    phi=np.arange(0,W,140,dtype=np.int64)
    def cell(left,right,branch=None,depth=0):
        nonlocal calls
        calls+=1
        x,y=sorted((s*left,s*right))
        t=a*D
        r=min(F,max(int(lo(D//2))*F//int(hi(D//2-right)),int(lo(W//(2*e)))*F//int(hi(W//(2*e)-R+left))))
        assert 90*F//100<r<=F
        p=[F]
        for j in range(10):p.append(p[-1]*r//F)
        assert p[4]>T
        I=np.arange(5,dtype=np.int64)
        span=width(np.array(p[:5]))
        l=(t+x)*I-span
        h=(t+y)*I+span
        l[0]=h[0]=0
        for i,j in combinations(range(5),2):
            assert dist((l[i]+h[i]-l[j]-h[j])//2)>(h[i]-l[i]+h[j]-l[j])//2+2
        L=np.maximum(fifth,np.array(p[:5]));H=np.full(5,F,dtype=np.int64)
        if branch is not None:l,h,L,H=branch
        # Power images of the mark at 1 support the invariant polygon.
        below=np.zeros_like(phi)
        for k in range(1,6):
            # The distance upper bound must be truncated at pi.
            q=lo(np.minimum(W//2,dist(phi-k*(t+x))+k*(y-x)))
            below=np.maximum(below,p[k]*q//F)
        for it in range(9):
            old=l.copy(),h.copy(),L.copy(),H.copy()
            # Upper support, allowing any point in each angular interval.
            mid=(l+h)//2
            dev=np.maximum(0,dist(phi[None,:]-mid[:,None])-(h-mid)[:,None])
            val=np.maximum(T,-((-H[:,None]*hi(dev))//F))
            hull=val.max(axis=0)
            for k in (1,):
                diff=np.minimum(W//2,dist(phi[None,:]-mid[:,None]-k*(t+x))+(h-mid)[:,None]+k*(y-x))
                support=((L*p[k]//F)[:,None]*lo(diff)//F).max(axis=0)
                below=np.maximum(below,support)
            rad=width(below)
            if np.any(below>hull):return True
            for i in range(1,5):
                m=mid[i]
                angle=m+(phi-m+W//2)%W-W//2
                good=np.delete(val,i,axis=0).max(axis=0)<below
                if good.any():
                    den=hi(dev[i][good])
                    assert den.min()>0
                    L[i]=max(L[i],(-(-below[good]*F//den)).max())
                    if L[i]>H[i]:return True
                    assert rad[good].max()<=W//4 and h[i]-l[i]<W//2
                    l[i]=max(l[i],(angle-rad)[good].max())
                    h[i]=min(h[i],(angle+rad)[good].min())
                if h[i]<l[i]:return True
                # Every future image is in this same polygon.
                for k in range(1,6):
                    coeff=lo(np.minimum(W//2,dist(phi-m-k*(t+x))+max(h[i]-m,m-l[i])+k*(y-x)))
                    coeff=coeff*p[k]//F
                    H[i]=min(H[i],np.min(hull*F//np.maximum(1,coeff)))
                    if H[i]<L[i]:return True
                    base=L[i]*p[k]//F
                    good=hull<base
                    if not good.any():continue
                    zone=width(-(-hull[good]*F//base)+4)-1
                    ok=zone*2>k*(y-x)
                    u=phi[good][ok]-k*(t+x)
                    v=m+(u-m+W//2)%W-W//2
                    lefts=v-zone[ok]
                    rights=v+zone[ok]-k*(y-x)
                    if np.any(rights>=h[i]):h[i]=min(h[i],lefts[rights>=h[i]].min())
                    if np.any(lefts<=l[i]):l[i]=max(l[i],rights[lefts<=l[i]].max())
                    if h[i]<l[i]:return True
            if (l==old[0]).all() and (h==old[1]).all() and (L==old[2]).all() and (H==old[3]).all():break
        order=[(i*pow(a,-1,5))%5 for i in range(5)]
        bounds=[]
        for i in order:
            u=int(l[i])-i*t
            v=int(h[i])-i*t
            if not -W//4<u<=v<W//4:return False
            A=int(L[i])*int(lo(max(abs(u),abs(v))))//F
            b0=int(lo(W//4-u))
            b1=int(hi(W//4-v))
            bounds.append((A,int(H[i]),min(b0,b0*int(L[i])//F),max(b1,-((-b1*int(L[i]))//F))))
        if assign(bounds,T):return True
        if depth>=9 or right-left>6:return False
        j=np.argmax(h-l)
        z=(l[j]+h[j])//2
        if z in (l[j],h[j]):return False
        a1=h.copy();a1[j]=z
        b1=l.copy();b1[j]=z
        return cell(left,right,(l.copy(),a1,L.copy(),H.copy()),depth+1) and cell(left,right,(b1,h.copy(),L.copy(),H.copy()),depth+1)
    stack=[(i,min(i+step,R)) for i in range(0,R,step)]
    calls=0
    while stack:
        i,j=stack.pop()
        if cell(i,j):continue
        if j-i==1:
            if verbose:print("open",e,T,i,j)
            return False
        m=(i+j)//2
        stack.extend([(i,m),(m,j)])
    print("PASS",e,T,calls)
    return True

def assign(bounds,T):
    A=sum(v[0]for v in bounds)
    C=int(lo(W//10))
    S=int(hi(W//4-W//10))
    assert 808*F//1000<C<810*F//1000 and 587*F//1000<S<589*F//1000
    if A<=0:return False
    for B in (min(0,sum(v[2]for v in bounds)),max(0,sum(v[3]for v in bounds))):
        amin=min(A*a+min(B*c,B*d) for a,b,c,d in bounds)
        if amin<=0:return False
        for a,b,c,d in bounds:
            if 2*max(abs(A*y-B*x) for x in (a,b)for y in (c,d))>amin:return False
        for j in range(5):
            m=[0]*5
            m[j]=1
            for k in range(5):
                acc=0
                for i,(a,b,c,d) in enumerate(bounds):
                    g=5*C*int(i==j)
                    f=S*(5*m[i]-sum(m))
                    u=g*A-f*B
                    v=g*B+f*A
                    acc+=min(u*a,u*b)+min(v*c,v*d)-4*abs(5*m[i]-sum(m))*F*(A+abs(B)+4)
                if acc<=0 or acc*acc<(5*F*T)**2*(A*A+B*B):return False
                m[(j+k+1)%5]+=2
    return True

if __name__=="__main__":
    for fifth,T in [(0,52000000),(95000000,62000000)]:
        for e in (7,8,9):assert certify(e,25,T,fifth,True)
