"""One-deletion compatibility via exact affine minorants on a sorted lift."""
import math
import numpy as np
from fractions import Fraction as Q
assert __debug__
P=3141592653589793
F=10**15
D=10**8
assert (1+Q(44,100)**2/12+Q(44,100)**4/20)/2 < Q(25,49)
def guard(h,k,t,mu,price):
    # model psi=2 pi k/h - t/1000 where k is signed.
    I=np.eye(h)
    A=np.roll(I,-k,axis=0)-I
    m=h-1
    for omit in range(h):
        target=[a for a in range(h) if a!=omit]
        for offset in range(-2*m,2*m+1):
            ids=[target[i%m]+h*(i//m) for i in range(offset,offset+m)]
            B=I[[j%h for j in ids]]-I[:m]
            C=[j-i-k for i,j in enumerate(ids)]
            dx=np.array([2*math.pi*c/h+t/1000 for c in C])
            M=np.vstack((B,math.sqrt(mu/490)*A))
            w=np.linalg.lstsq(M,np.r_[-dx,np.zeros(h)],rcond=None)[0]
            slope=.98*(dx+B@w)
            alpha=min(1.,.43999/max(abs(slope)))
            s=[round(float(v)*D*alpha) for v in slope]
            u=[round(float(v)*D*alpha) for v in (2*mu/1000)*(A@w)]
            assert all(100*abs(x)<=44*D for x in s)
            # Exact lower bound. Keep the rounding residual against |w_i|<=2 pi.
            r=[0]*h
            for i,j in enumerate(ids):
                r[j%h]+=s[i]
                r[i]-=s[i]
            for i in range(h):
                r[(i+k)%h]+=u[i]
                r[i]-=u[i]
            turn=sum(x*y for x,y in zip(C,s))
            v=Q(2*min(P*turn,(P+1)*turn),h*F*D)+Q(t*sum(s),1000*D)
            v-=Q(25*sum(x*x for x in s),49*D*D)
            v-=Q(250*sum(x*x for x in u),mu*D*D)
            v-=Q(7*sum(abs(x) for x in r),D)
            assert v>=Q(price,1000),(h,k,t,mu,omit,offset,float(v),price)
    print("PASS",h,k,t,mu,price)
for t,charges in [(210,[31,57,79,95,111,126,135]),(230,[32,58,80,98,129,152,162]),(240,[33,59,80,99,129,163,177])]:
    for mu,b in zip([50,100,150,200,300,450,600],charges):
        guard(12,-4,t,mu,b)
