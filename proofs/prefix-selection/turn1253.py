"""One shifted stride. All fixed point, scale 10^9."""
from math import isqrt
from fractions import Fraction as F
from functools import lru_cache
assert __debug__
M=10**9
def dn(a,b=M):return a//b
def up(a,b=M):return -((-a)//b)
def rt(a):return 1+isqrt(a*M)
def u(a,b):return up(a*b)
def d(a,b):return dn(a*b)
def div(a,b):return up(a*M,b)
def inv(a):return div(M,a)
def sq(x):return u(x,x)
def co(x):return M-up(x*x,2*M)
def si(x):return x-up(x**3,6*M**2)
def asin(x):
 assert 0<=x<=550000000
 l=0;r=600000000
 while r-l>1:
    t=(l+r)//2
    if si(t)>x:r=t
    else:l=t
 assert si(r)>x
 return r
s=342020144;c=939692621;b=349065851
def coeff(p):
 def norm(w):
    v=sum(a*a for a in w)-sum(w)**2/F(9)
    return 1+isqrt(v.numerator*M*M//v.denominator)
 w=[];sp=[]
 for j in range(9):
    a=[0]*9
    for i in range(8):
        if i<8-j:a[i]-=1
        else:
            k=i
            while k!=(i+p+1)%9:a[k]+=1;k=(k+p)%9
    w.append(norm(a))
    a=[0]
    for i in range(9):
        r=i*p%9
        a.append(a[-1]+int(r<j)+F(int(r==j),2)-F(2*j+1,18))
    assert a[-1]==0
    sp.append(norm(a[1:]))
 return w,max(sp)
params={p:coeff(p) for p in [-2,-4]}
def bounds(p,z,l,r,V,debug=False):
 # l,r endpoints of S
 A=60250000 if p==-4 else 67510000
 w,sp=params[p]
 mu=up(r,9);Q=div(V+l,d(l//9,l//9))
 T=asin(div(u(s,mu),z))
 assert T<=520000000 and z>=700000000
 Y=div(u(sq(s),V),co(T)**2//M)
 K=d(s-1,(l-up(Y,2))//9)
 R=max(T-b+1,b-K)
 a=div(rt(V),co(T))
 S=l-up(Y,2)
 L=u(M-c+1,r)+up(c*Y,2*M)
 ds=2*u(c+up(s*R,3*M),Y)
 assert K>220000000 and R<260000000 and L<z*(M-170000000)//M
 # one omitted
 opts=[]
 for v in range(z,M,20000000):
    h=min(v+20000000,M)
    # |d| >= sin(t)-sin(b)
    D=max(0,(K*M)//h-s)
    q=Q-M*M//h
    q=max(q,8*M)
    opts.append((v,q,rt(u(q,max(0,Y-d(v,d(D,D)))))))
 # assignment
 def finish(X):
    if X>350000000:return -M
    D=u(860662966,X);E=div(X,2*(s-1))
    # |sum a sin(v-d)| <= sqrt(V) E + D Y/2 + E^2 D/6 + sqrt(Y) E D/2
    H=div(u(rt(V),E)+up(D*Y,2*M)+up(sq(E)*D,6*M)+up(u(rt(Y),E)*D,2*M),d(l,co(D+R)))
    W=D+H+R
    if debug:print('last',X,D,H,R,W)
    if u(c,W)>d(z,d(s-1,co(W))):return -M
    # expand B=a[v+theta-sin d]+error
    m=D+H
    Z=sq(E)+9*sq(H)
    err=up(Y*m,2*M)+up(u(rt(Y),rt(Z))*m,2*M)+up(m*Z,6*M)
    span=u(mu,u(sp,X))+u(rt(V),E)+rt(2*Y)+err
    return d(c-1,d(z,co(W)))-2*u(s,span)
 def cost(y):
    # select tilt
    assert 0<=y<=230000000 and y<K
    gain=d(S,d(s-1-A,si(y))-up(c*y*y,2*M*M))
    budget=L-gain
    opposite=ds-9*d(K,y)
    H=u(r,u(A,y))
    J=300000000
    t=T-y
    v=u(a,y)
    for it in range(5):
       X=div(div(v+rt(sq(v)+4*u(J,H)),2*J),isqrt(M*z))
       J=max(J,M//2-up(6*t*t+4*t*X+X*X,24*M))
    return budget,opposite<gain,X
 def cross(y,X):
    J=max(0,min(8*(b-1-y)+2*j*y-u(w[j],X) for j in range(9)))
    # dual .484 applied at J/q < .35
    return min(v+d(484000000,(max(0,J-m)**2)//q)for v,q,m in opts)
 return cost,cross,finish
def verify(p,z,l,r,V,x,debug=False):
 cost,cross,finish=bounds(p,z,l,r,V,debug)
 X=100*M
 for i in range(100):
    def ok(t):
        y=t*10000
        C,o,_=cost(y)
        return o and C<min(2*(z-x),cross(y,X)-x)
    lo=-1;hi=min(22000,(z-400000000)//10000)
    if not ok(hi):return False
    while hi-lo>1:
       t=(lo+hi)//2
       if ok(t):hi=t
       else:lo=t
    nxt=cost(hi*10000)[2]
    if debug:print('step',hi,nxt)
    if nxt>=X:return False
    X=nxt
    if finish(X)>=x:return i+1
 return False
def allrows(p,z,x,step=50000,debug=False):
 z*=1000000;x*=1000000
 a=[max(z,v*1000000) for v in ([1000,980,960,940,920,900,795,795,590] if p==-4 else [1000,977,955,933,910,765,765,765,765])]
 def var(t):
    return up(sum(t)**2*sum(inv(v) for v in t),81*M*M)-sum(t)
 rows=0;worst=0
 for i in range(1,9):
    f=[M]*i+a[i:]
    for j in range(a[i],M,step*1000):
        v=f.copy();v[i]=j
        w=v.copy();w[i]=min(j+step*1000,M)
        V=max(var(v),var(w))
        k=verify(p,z,sum(v),sum(w),V,x,debug)
        if not k:return False,(i,j)
        worst=max(k,worst);rows+=1
 return True,(rows,worst)
routes=[(-4,700,365),(-4,730,410),(-4,765,450),(-4,780,475),(-4,795,490),(-4,850,565),(-4,870,595),(-2,765,445),(-2,800,505),(-2,850,575),(-2,935,680)]
def trig():
 from math import factorial
 pi=F(3141592653589793,10**15)
 def cs(x):
    assert abs(x)<2
    return sum((-1)**i*x**(2*i)/factorial(2*i) for i in range(12))
 e=F(1,10**12)
 assert b-1<(pi/9-e)*M<(pi/9+e)*M<b
 for v,y in [(s,7*pi/18),(c,pi/9)]:
    assert v-1<(cs(y)-e)*M<(cs(y)+e)*M<v
 for D,J,A in [(2*pi/9,7,60250000),(pi/6,10,67510000)]:
    assert (cs(pi/9)+e)*(cs(D)+e)+(F(s-A,M))*(cs(pi/2-D)+e)<cs(pi/J)-e
if __name__=='__main__':
 trig()
 n=0
 for p,z,x in routes:
    passed,(rows,worst)=allrows(p,z,x,20000)
    assert passed
    n+=rows
    print(p,z,x,rows,worst)
 print('PASS',n)
