"""A common budget for the two pentagons."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from turn1263 import F,M,rt,up,dn,u,d,div,sq,inv,co,si,su,cu,isqrt
b=314159266;s=309016995;c=951056517;A=76912000
def asin(x):
 assert 0<=x<=690000000
 l=0;r=800000000
 while r-l>1:
    t=(l+r)//2
    if si(t)>x:r=t
    else:l=t
 assert si(r)>x
 return r
def norm(a,v,q=1):
 return rt(up(sum(x*inv(t)for x,t in zip(sorted(x*x for x in a),v)),q*q))
def miss(j,v):
 J=j-j%2
 a=[-int(i<9-j)+int(9-J<=i<9)for i in range(10)]
 for i in range(1,1+J//2):a[(11-2*i)%10]+=1
 return norm([5*x-sum(a[k%2::2])for k,x in enumerate(a)],v,5)
def one(z,x,v,w,debug=False,z9=765000000):
 l=sum(v);r=sum(w);mu=up(r,10)
 V=max(up(sum(t)**2*sum(inv(q) for q in t),100*M*M)-sum(t) for t in (v,w))
 Q=sum(inv(q)for q in v)
 weights=[miss(j,v)for j in range(10)]
 C=[-2,-1,0,1,2]
 point=norm(C+[0]*5,v,5)
 adj=norm(C+C,v,5)
 opts=[(a,min(a+20000000,M))for a in range(z,M,20000000)]
 def test(lo,hi,initial=False):
    t=b-lo
    st=su(t)
    T=asin(div(u(st,mu),z))
    assert T<=570000000 and z>=580000000
    den=M-up(T*T+T*t+t*t,6*M)
    Y=div(u(sq(st),V),den**2//M)
    K=d(si(b-1-hi),(l-up(Y,2))//10)
    R=up(u(st,mu)*(M-z),d(z,co(T)))
    R=min(R,T-u(st,mu))
    # asin q>=q+q^3/6
    R=min(R,T-u(st,mu)-u(st,mu)**3//(6*M*M))
    H=u(r,u(A,su(hi)))
    B=u(M-co(t)-t**4//(24*M**3)+up(t**6,720*M**5),r)+up(cu(b-1-hi)*Y,2*M)+H
    if B>=2*(z-x) or B>=d(z,880000000):return 'multiple'
    Opp=H+2*u(cu(b-1-hi)+up(st*R,3*M),Y)-20*d(K,lo)
    if initial:return '' if B<z-x and Opp<0 else 'initial'
    def bound(U):
        J=300000000
        for it in range(5):
            N=rt(div(U,J));X=div(N,isqrt(M*z))
            J=max(J,M//2-up(6*T*T+4*T*X+X*X,24*M))
        return N,X
    N,X=bound(H)
    L=max(0,min((9-j%2)*(b-1-hi)+2*(j-j%2)*lo-u(weights[j],N) for j in range(10)))
    for a,h in opts:
        if a-x>B:break
        q=max(9*M,Q-M*M//h)
        D=max(0,K*M//h-st)*M//cu(b-1-hi)
        Y0=max(0,Y-d(a,d(D,D)))
        j0=max(0,L-rt(u(q,Y0)))
        lam=div(u(970000000,div(j0,q)),z)
        assert lam<=600000000
        rate=970000000-u(sq(970000000),M//2+up(sq(lam),16))
        if a+d(rate,(j0*j0)//q)<=B+x:return 'partial'
    if Opp<0:return ''
    Np,Xp=bound(Opp)
    # Opposite winding tie
    gap=2*(b-1)-u(adj,N)-up(u(rt(Q),Np+2*rt(Y)),10)
    K0=u(st,mu)
    R2=asin(div(K0,z9))-K0-K0**3//(6*M*M)
    if gap<=max(R,2*R2):return 'ordering'
    invcost=up(max(0,2*R-gap),10)
    alt=up(u(rt(Q),Np),20)+invcost
    D=u(point,N)+alt+up(4*R,5)
    L2=rt(sq(div(X,1175570504)+rt(div(Y,z)))+10*sq(alt))
    # rotation bound
    if D>420000000:return 'point'
    H0=div(u(rt(V),L2)+up(D*sq(L2),6*M),d(l,co(D)))
    W=D+H0
    if W>410000000 or su(W)>d(z,690000000):return 'rotation'
    q=div(asin(div(su(W),z)),W)
    assert M<=q<4*M
    if u(M+q,W)>1240000000:return 'angle'
    weighted=norm([a*M for a in C]+[a*q for a in C],v,5*M)
    small=K0+K0**3//(6*M*M)
    total=sum(asin(div(K0,a))-small for a in v)
    cost=min(4*(u(q,R2)+R),max(4*u(q,R2),4*R+u(q,max(0,total-R))))
    dif=u(weighted,N)+u(M+q,alt)+up(cost,5)+u(q-M,H0)
    if dif>2*(b-1):return 'local'
    q=div(asin(div(su(W),z9)),W)
    assert M<=q<4*M
    weighted=norm([a*M for a in C]+[a*q for a in C],v,5*M)
    cost=min(4*(u(q,R)+R2),4*u(q,R)+max(0,total-R))
    dif=u(weighted,N)+u(M+q,alt)+up(cost,5)+u(q-M,H0)
    if dif>2*(b-1):return 'local2'
    if d(z,d(2*(c-1),co(W)))<8*u(s,W):return 'far'
    # variance of sine is at most that of its angle
    E0=div(X,1175570504)+u(rt(Y),div(M+z,2*isqrt(M*z)))
    E1=rt(sq(E0)+2*u(alt,u(rt(V),E0))+u(r,sq(alt)))
    ext=d(z,d(c-1,co(W)))-u(s,u(rt(r-z),min(E1,L2)))
    if debug:print(lo,hi,D,H0,X,Np,R,gap,ext)
    if ext<x:return 'ext'+str(ext)
    return ''
 top=235000000
 why=test(top,top,True)
 if why:return why
 def visit(a,h):
    why=test(a,h)
    if not why:return 1
    if h-a<20000:return (why,a,h)
    m=(a+h)//2
    k=visit(a,m)
    if type(k)!=int:return k
    b0=visit(m,h)
    if type(b0)!=int:return b0
    return k+b0
 return visit(0,top)
def check(z,x,z9=765,step=20000):
 z*=10**6;x*=10**6
 a=[max(z,v*10**6) for v in [1000,977,955,933,910,z9,z9,z9,z9,z//10**6]]
 assert a==sorted(a,reverse=True)
 rows=0;worst=0;n=0
 for i in range(1,10):
    f=[M]*i+a[i:]
    for j in range(a[i],M,step*1000):
        v=f.copy();v[i]=j
        w=v.copy();w[i]=min(j+step*1000,M)
        k=one(z,x,v,w,z9=z9*10**6)
        if type(k)!=int:return False,(i,j,k)
        worst=max(k,worst);rows+=1;n+=k
 return True,(rows,worst,n)
def trig10():
 from math import factorial
 pi=F(3141592653589793,10**15)
 def cs(x):
    assert abs(x)<2
    return sum((-1)**i*x**(2*i)/factorial(2*i)for i in range(12))
 e=F(1,10**12)
 assert b-1<(pi/10-e)*M<(pi/10+e)*M<b
 for v,y in [(s,2*pi/5),(c,pi/10)]:
    assert v-1<(cs(y)-e)*M<(cs(y)+e)*M<v
 assert 2*(cs(3*pi/10)-e)*M>1175570504
 assert (cs(pi/10)+e)*(cs(pi/6)+e)+F(s-A,2*M)<cs(pi/9)-e

if __name__=='__main__':
 trig10()
 assert co(1460000000)+up(1460000000**4,24*M**3)+3-up(1460000000**6,720*M**5)+up(1460000000**8,40320*M**7)<120000000
 assert 146**2+2*146*57+3*57**2 < 48000
 for z,x in [(580,170),(585,185),(590,195),(595,210),(600,225),(605,235),(610,245),(615,260)]:
    ok,val=check(z,x)
    assert ok
    print('PASS',z,x,val)
