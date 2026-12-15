"""Exact path certificate on four specified sets of ordered radii. Standard library only."""
from fractions import Fraction as Q
from math import floor, ceil

F = 10**9
pl, pu = Q(3141592653589,10**12), Q(3141592653590,10**12)
def ceildiv(x,y): return (x+y-1)//y

def radial(C,B,L,U):
    # Cost for a source i receiving column j. The adversary can
    # choose the endpoint of that column's radius interval.
    def cost(i,j):
        d = B[j]-F*C[i]
        return d*(L[j] if d>=0 else U[j])
    n=len(C)
    out={}
    for l in range(n):
        out[l,l+1]=cost(l,l)
        states={(l,l):0}
        for k in range(l+1,n):
            out[l,k+1]=min(v+cost(s,k)+cost(k,t) for (s,t),v in states.items())
            nxt={}
            for (s,t),v in states.items():
                for key,val in [((k,t),v+cost(s,k)),((s,k),v+cost(k,t))]:
                    if key not in nxt or val<nxt[key]:nxt[key]=val
            states=nxt
    return out

def chord(k,x):
    # x is the upper distance in units of one edge, below 1/2.
    # Bound 1-cos(pi/k)/cos((1-2x)*pi/k) from above.
    u=pu/k
    v=pl*(1-2*x)/k
    assert 0<=v<=u<1
    return 1-(1-u**2/2+u**4/24-u**6/720)/(1-v**2/2+v**4/24)

def angular(T,count,Lmin,rec):
    # Input T and Lmin scaled by F. rec is the reciprocal sum rounded up.
    if not T or not Lmin:return 0
    s=min(7*Lmin//10,T*F//rec)
    y=ceildiv(s*s*F,Lmin*Lmin)
    fac=F+ceildiv(y,12)+ceildiv(y*y,20*F)
    pay=s*T//F-ceildiv(s*s*rec*fac,2*F**3)
    x=T//count
    alt=count*Lmin*x*x*(12*F**2-x*x)//(24*F**4)
    return max(0,pay,alt)

def panel(e,p,L,U,rows,r,N):
    n=len(L)
    assert (p*e+1)%11==0 and 0<=r<N
    E=ceil(F*min(chord(11,Q(r+1,N*e)),chord(e,Q(N-r,N*11))))
    C=[0]*n
    B=[0]*n
    for l,h,y,w in rows:
        assert 0<=l<h<=n and w>=0 and abs(y)<=200
        for k in range(l,h):
            C[k]+=w
            B[k]+=w*(F-E-ceildiv(y*y*F,2000000))
    assert all(x>=y for x,y in zip(C,C[1:]))
    theta0=2*pl*(p+Q(r,N*e))/11
    theta1=2*pu*(p+Q(r+1,N*e))/11
    def target(j,y):
        low=j*(theta0+Q(y,1000)); high=j*(theta1+Q(y,1000))
        assert low>0
        k=floor(low/(2*pu))
        return floor(F*max(0,min(low-2*k*pu,2*(k+1)*pl-high)))
    angle={(j,y):target(j,y) for j in range(1,n+1) for y in set(t[2] for t in rows)}
    price=radial(C,B,L,U)
    dist=[0]+[None]*n
    for l in range(n):
        q=0
        for h in range(l+1,n+1):
            if L[h-1]:q+=ceildiv(F**2,L[h-1])
            z=dist[l]+price[l,h]
            for a,b,y,w in rows:
                if a<=l and h<=b:z+=F*w*angular(angle[h-l,y],h-l,L[h-1],q)
            if dist[h] is None or z<dist[h]:dist[h]=z
    return dist[-1]

tests = [
    (12,10,20,[1000,936,886,810,730,645,556,494,434,364,253],
     [[0,13,0,100],[0,14,0,100],[0,15,0,100],[0,16,0,100]]),
    (13,5,40,[980,920,856,741,669,593,515,433,349,263,175],
     [[0,21,-33,1000],[0,13,0,100]]),
    (14,7,12,[960,904,849,789,515,459,401,308,247,148,55],
     [[0,14,-48,70],[0,17,-56,8],[0,20,-60,3],[0,19,-49,13],[14,21,0,49],[0,16,-56,8],[0,15,-30,7],[0,18,-10,6]]),
    (15,8,45,[965,889,837,781,722,466,417,365,292,203,147],
     [[0,15,-25,100],[0,21,50,700]]),
]
def replay():
    for e,p,width,a,rows in tests:
        L=[900]*10+[min(900,v-width) for v in a]
        U=[1000]*10+[min(1000,v+width) for v in a]
        if e==12:
            L=[860]*13+L[13:16]+[0];U=[1000]*13+U[13:17]
        else:
            L.append(0);U.append([10,2,2][e-13])
        assert all(0<=l<=u<=1000 for l,u in zip(L,U))
        assert L==sorted(L,reverse=True)
        L=[u*(F//1000) for u in L]
        U=[u*(F//1000) for u in U]
        N=32
        costs=[panel(e,p,L,U,rows,r,N) for r in range(N)]
        print(e,costs.index(min(costs)),min(costs),flush=True)
        assert min(costs)>0
def small_check():
    # Separate diagnostic of the directed two-arm recurrence on fixed profiles.
    from itertools import permutations
    for n in range(1,8):
        C=[(n-t)**2 for t in range(n)]
        B=[F*x-3*t for t,x in enumerate(C)]
        v=[(n-t)**3 for t in range(n)]
        out=radial(C,B,v,v)
        for l,h in out:
            brute=min(sum(v[k]*(B[k]-F*C[l+t]) for t,k in enumerate(p))
                      for p in permutations(range(l,h))
                      if all(max(p[:r])>=l+r for r in range(1,h-l)))
            assert out[l,h]==brute
    print('fixed profiles through 7 checked')
if __name__=='__main__':
    small_check()
    replay()
