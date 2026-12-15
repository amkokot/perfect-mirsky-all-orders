"""Two winding proof. Exact verification follows numerical proposals."""
import os
for name in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS"):os.environ[name]="1"
import numpy as np
from scipy.optimize import minimize
from fractions import Fraction as Q
from math import isqrt, factorial
assert __debug__
P=Q(3141592653589,10**12)
def ceil(x):return -((-x)//1)
def up(x):return Q(ceil(x*10**9),10**9)
def dn(x):return -up(-x)
def poly(x,k,n):
    assert 0<=x<4
    return sum((-1)**i*x**(2*i+k)/factorial(2*i+k) for i in range(n))
def sn(x):return dn(poly(x,1,6))
def su(x):return up(poly(x,1,7))
def cs(x):return dn(poly(x,0,10))
def cu(x):return up(poly(x,0,11))
def sqrt(x):return Q(1+isqrt(x*10**18//1),10**9)
def slopes(n,r,p,q,j):
    d=np.array([np.roll(np.eye(n),s,axis=1)-np.eye(n) for s in (-r,1+r)])
    prob=np.array([1-p,p],float)
    v=np.eye(n)[0]-float(q)*np.eye(n)[j]
    v-=v.mean()
    H=(prob[:,None,None]*d.transpose(0,2,1)@d).sum(axis=0)
    C=d@np.linalg.solve(H+np.ones_like(H),v)
    return C*prob[:,None]

def win(a,r,pl,ph,verbose=False):
    assert 0<pl<=ph<1
    n=len(a)
    assert 9<=n<=20 and sorted(a,reverse=True)==a and a[0]==1000 and a[-1]>=600
    a=[Q(v,1000) for v in a]
    z=min(a)
    L=[([Q(1)]*k+a[k:]) for k in range(n+1)]
    b=dn(P/n);B=up((P+Q(1,10**12))/n)
    s,S=sn(b),su(B)
    mass=sum(a)
    V=max((sum(v)/n)**2*sum(1/t for t in v)-sum(v) for v in L)
    # Tilt measured by its tangent.
    Y=Q(0)
    for it in range(12):
        beta=B+Y
        loss=n*(1-cs(B)+S*Y)
        cap=Q('1.5')
        if not (z*(1-cu(cap))>loss and sqrt(n*loss/(z*Q('.41')))<3*P-n*Y and beta<Q('.6')):
            return False
        for t in range(5):
            J=dn(Q(1,2)-(cap**2+2*cap*beta+3*beta**2)/24)
            if J<=0:return False
            err=up((S+Y)*sqrt(V/z))
            bound=up((err+sqrt(err*err+8*J*n*S*Y/z))/(2*J))
            cap=min(cap,beta+bound)
        J=dn(Q(1,2)-(cap**2+2*cap*beta+3*beta**2)/24)
        if (S+Y)**2*V < 4*J*mass*2*s*Y*min(pl,1-ph):break
        Y=up((S+Y)**2*V/(4*J*mass*2*s*min(pl,1-ph)))+Q(1,10**6)
    else:return False
    if Y>=s:return False
    assert Q("1.5")+2*Y<P/2 and Y<=4*s*min(pl,1-ph)
    if verbose:print('params',float(V),float(Y),float(J))
    plan=np.array(L,float)
    def support(q,j,run=1):
        worst=Q(0)
        for p in (pl,ph):
            C=slopes(n,r,p,q,j)
            if run>1:C=sum(np.roll(C,i,axis=1) for i in range(run))
            prob=np.array([1-p,p],float)
            def obj(x):
                t,c1,c2=x
                if t<=0:return 100.
                R=np.array([c1,c2])[:,None]+t*C/prob[:,None]
                M=np.sort(R*R,axis=1)@(1/plan.T)-2*R.sum(axis=1)[:,None]+plan.sum(axis=1)
                return (prob@M).max()/t
            sol=minimize(obj,[.35,.90,.90],method="Nelder-Mead",options={"maxiter":100})
            A=np.array([np.roll(np.eye(n),d,axis=1)-np.eye(n) for d in (-r,r+1)])
            M=np.vstack([(a.T) for a in A]).reshape(2,n,n).transpose(1,0,2).reshape(n,2*n)
            U=np.eye(2*n)-np.linalg.pinv(M)@M
            h,c1,c2=sol.x
            x0=np.r_[h,c1,c2,np.zeros(2*n)]
            def fg(x):
                t=x[0]
                H=U@x[3:]
                Y=C+H.reshape(2,n)
                T=t*Y/prob[:,None]+x[1:3,None]
                order=np.argsort(T*T,axis=1)
                R=np.take_along_axis(T,order,axis=1)
                B=R[:,:,None]-plan.T[None,:,:]
                cost=(B*B/plan.T[None,:,:]).sum(axis=1)
                scores=prob@cost
                k=np.argmax(scores)
                gr=np.take_along_axis(2*B[:,:,k]/plan[k],order.argsort(1),axis=1)
                return scores[k]/t, np.r_[(np.sum(gr*Y)-scores[k]/t)/t,prob*np.sum(gr,axis=1)/t,U.T@gr.ravel()]
            op=minimize(fg,x0,jac=True,method="L-BFGS-B",bounds=[(.002,4)]+[(None,None)]*(2+2*n),options={"maxiter":100})
            C=C+(U@op.x[3:]).reshape(2,n)
            t,c1,c2=[Q(round(x*10**6),10**6) for x in op.x[:3]]
            assert t>0
            coeff=[[Q(round(x*10**7),10**7) for x in row] for row in C]
            v=[(1 if i==0 else 0)-(q if i==j else 0)-(1-q)/n for i in range(n)]
            if run>1:v=[Q(int(i<run))-Q(run,n) for i in range(n)]
            for row,step in zip(coeff,(-r,r+1)):
                for i,x in enumerate(row):
                    v[i]+=x
                    v[(i+step)%n]-=x
            assert sum(v)==0
            remainder=7*sum(abs(x) for x in v)
            for sign in (-1,1):
                values=[0]*(n+1)
                for idx,(row,w,c) in enumerate(zip(coeff,(1-p,p),(c1,c2))):
                    y=sign*Y*(2*idx-1)
                    R=[S*t*x/w+(S-y*cs(B))*c for x in row]
                    sq=sorted(x*x for x in R)
                    if sq[-1]>Q('.49')*z*z:return 10
                    K=1+Y*Y/2
                    # Upper on K - cos b - y sin b.
                    mult=up(K-cs(B)-y*(s if y>0 else S))
                    g=sum(R)
                    v=-g*((b if g>=0 else B)-y)+abs(g)*Y**3/3
                    def charge(x,a):
                        z0=x/(a*a)
                        return up(x/(2*a)*(1+z0/12+z0**2/20))
                    value=up(v+n*mult+sum(charge(x,1) for x in sq))
                    values[n]+=w*value
                    for i in reversed(range(n)):
                        value+=charge(sq[i],a[i])-charge(sq[i],1)+mult*(a[i]-1)
                        values[i]+=w*value
                worst=max(worst,up(remainder+max(values)/(S*t)))
        return worst
    D=support(Q(0),1)
    if D>Q('.5'):return False
    H=up(((1-z)/2+D**2/6)*n*D/(mass*cs(D)))
    def gap(k,m):
        u=(k*m)%n
        x=2*b*min(u,n-u)
        return 2-2*cu(x)
    lam=min((1-p)*gap(k,-r)+p*gap(k,1+r)for p in (pl,ph)for k in range(1,n))
    assert lam>0
    R=up((S+Y)*sqrt(V/(z*lam))/J)
    H=min(H,up((sqrt(V)*R+D*R*R/6)/(mass*cs(D))))
    W=up(D+H)
    if W>Q('.46'):return False
    high=up((1+W*W*(1/z**2-1)/5)/z)
    while high*W<1 and sn(high*W)<su(W)/z:high+=Q(1,1000)
    if high*W>=1:return False
    if verbose:print('bounds',float(D),float(H),float(W),float(high))
    end=0
    for j in range(1,(n-1)//2+1):
        angle=(2*j+1)*b
        if z*(cs(B)-cu(angle))*cs(W)<(max(S,min(1,P+Q(1,10**12)-angle)-s)+2*j*S)*W:end=j
    if (1+high)*W+2*end*B>P:return False
    for j in range(1,end+1):
        for q in (Q(0),high):
            if (1+q)*D+abs(q-1)*H<=2*j*b:continue
            val=support(q,j) if q else D
            if verbose:print('step',j,float(q),float(val+abs(q-1)*H),float(2*j*b))
            if val+abs(q-1)*H>2*j*b:return False
    return Y,D
