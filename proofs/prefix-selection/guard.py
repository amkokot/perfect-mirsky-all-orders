"""Second scalar proof. Python stdlib only. Run python3 -I -S -B guard.py.
Rational bounds, no imports from the inherited evaluator or local kernel.
The tests retain separate constants for the two classes.
"""
from fractions import Fraction as Q
from math import isqrt, comb, factorial
from pathlib import Path
import ast, re
assert __debug__
scale=10**22
def dn(x):
    return Q(int(x*scale//1),scale)
def up(x):
    return -dn(-x)
def sqrt(x):
    assert x>=0
    return Q(1+isqrt(x*scale**2//1),scale)
def lower_sqrt(x):
    return sqrt(x)-Q(1,scale)
def atan_inv(n):
    return sum(Q((-1)**i,(2*i+1)*n**(2*i+1)) for i in range(24))
pi=Q('3.141592653590')
assert pi-Q('1e-12') < 16*atan_inv(5)-4*atan_inv(239)-Q('1e-26') < pi-Q('2e-26')
assert 16*Q(1,49*5**49)+4*Q(1,49*239**49)<Q('1e-26')
def poly(x,k,count):
    assert 0<=x<=1
    return sum((-1)**i*x**(2*i+k)/factorial(2*i+k) for i in range(count))
def sinc(x):return dn(poly(x,1,10)/x)
def sine(x):return dn(poly(x,1,10))
def sin_up(x):return up(poly(x,1,11))
def cosine(x):return dn(poly(x,0,10))
def tan_up(x):return up(sin_up(x)/cosine(x))
def asin(x):
    assert 0<=x<=Q('.72')
    return up(sum(Q(comb(2*i,i),(2*i+1)*4**i)*x**(2*i+1) for i in range(39))+x**79/(1-x*x))
def log_bound(t):
    x=sin_up(t)**2
    assert 0<x<1
    return up((sum(x**i/(2*i+1) for i in range(100))+x**100/(1-x))/2)

def test(h,rho,Z,V,theta,west):
    n=160
    rho,Z,V,th=Q(rho,1000),Q(Z,1000),Q(V,1000),Q(theta,100)
    assert h>=120 and h*rho>=86 and Q('.81')<=th<=Q('.85')
    assert Q('.53')<=rho<=1 and 1<Z<=Q('1.085') and 1<V<=Q('1.13')
    X,L,zz=(Q('7.7'),4,Q('.315')*n) if west else (Q('5.8'),13,Q('3.8')*n*n/80)
    dt,y,t=Q('.333'),Q('.044'),Q('.22')
    s=pi/h
    g=2*s
    aa=asin(pi/(h*rho))
    assert aa<Q('.037') and (1+tan_up(aa)**2/2)*pi**2<Q('9.89')
    assert rho>pi**2/(2*h) and sinc(aa)>Q('.999')
    uc=2*asin(sqrt(Q('1.12')*pi**2/(h*rho**2)))
    chi=sinc(uc/2)**2
    ch=sinc(th)**2
    assert ch/Z>Q('.625') and 4*sinc(asin(sqrt(Q('2.5')*pi**2/(h*rho**2))))**2/Z>Q('2.70')
    assert 2*chi>(1+y)*Z and (1+y)*(Z-t/V)<chi
    z=1-t
    gl=pi/(h*z)
    eps=up(2-2*gl/tan_up(gl))
    assert 0<eps<Q('.001') and 4*cosine(gl)**2>Q('3.9') and (1+1/Q('.007'))/z**3<400
    assert (1+1/lower_sqrt(Q('3.9')))**2/(1-1/Q('3.9'))<Q('3.1')
    def bb(v):return 2-v-V-Q('1.007')*V*v/(1-v)-eps
    a=Q('.10')
    for b in a,t: assert b*bb(b)>y*((1-b)**2+eps*b)
    ct0=up(1/bb(a))
    vo=V*ct0
    co=up((sqrt(a*vo)+sqrt(Q(1,600)))**2/Q('.90'))
    ce=vo+co+Q('.367')
    assert 1/(Q('.7')*Q('3.9'))<Q('.367')
    area=dn(1/Z-sqrt((1-1/Z)*((1+y)/chi-1/Z))-uc*g*(1+y)/(6*chi))
    m0=dn((1-ce*y+Q('.90')*(area-(a+1/Q('1.4'))*y))/2)
    assert m0>Q('.59')
    cm=Q('4.47')/(Q('3.6')*m0)
    pm=Q('3.6')/cm-1
    assert pm>0 and (1+Q(10,9))**2/sinc(s)**2<Q('4.47') and Q(10,9)**2/sinc(s)**2<Q('1.25')
    near=up(cm*(1+1/pm)*ce**2*y+Q('.125')*ct0+co+Q('3.1')+2*vo)
    grid=dn(2*s/tan_up(s))
    def pp(e,angle,u):
        return up((e+1-grid/Z+2*sqrt((1-1/Z)*(e/u-1/Z))+sin_up(g)*angle*e/(3*u))/(e-1))
    ct=max(8,near,pp(1+y,uc,chi),pp(Q('1.12'),2*th,ch))
    cb=up(max((2+y)/y,Q('2.4')*ct0+1/Q('.7')+Q('.367')+co+1+vo))
    kp=11+15*(Z-1)
    p=Q('.05')
    q=1-p
    r=lower_sqrt(1-X/n**2)
    e0=sqrt(p*X/(n*q))
    es=sqrt(p*X/q)/n
    v=up(Z*X/(n*n*q*r*sinc(th/2)**2))
    b0=1-v/2
    angle=up(2*th+asin(up(e0/(r*rho)))+sqrt(v)/b0)
    assert b0>Q('.99') and angle<2 and r>Q('.9998') and kp<15
    m=rho-e0-Q('.0002')
    assert m>0
    G=up(2*Z/chi)
    assert zz>G/2
    F=up(Q('3.6')*G*(1+V*n/22)/(zz*(zz-G/2)))
    C=up(log_bound(angle/2)/(2*m*m*b0**3))
    sh=2*tan_up(s)
    ch0=cosine(s)
    A=up(sh*C*F/ch0)
    Mc=up((h*tan_up(s))**2/((1-dt)*ch0**2*(r-es)**2))
    assert Mc<15 and r-e0/rho-2*es>0 and sh/(2*rho**2*(r-e0/rho-2*es)**2)<1
    assert 4*r*rho*rho*sine(th/2)**2*h>kp and dt>2*A/q and th>s
    la=up(1/(1-sqrt(v)-g*g))
    assert 0<la<2 and sh*la/2<1 and (s**4/4+s**2)*h**2<10
    S=sh*(C*(2*ct+cb*F)+2*la)
    rn=(dt-2*A/q)*4*rho*rho*h*sine((th-s)/2)**2-pi**2-Mc*(Z-1)-20*A/q
    rl=11-pi**2-20*A/q-kp*500*G*V*(Q(L,n*11))**2/ch0-2*V*h*sh/ch0*C*F
    assert S<1 and rn>0 and rl>0,(h,west,float(S),float(rn),float(rl))
    return [(v*10**6)//1 for v in (1-S,rn,rl)]

def bad():
    f=Q('.56')
    H=Q('.96')
    peak=0
    for j in range(530,1000):
        a,b=Q(j,1000),Q(j+1,1000)
        x=min(Q('.085')/4,(1-lower_sqrt(a))**2/(a+f*max(0,H-a)))
        peak=max(peak,Q('9.89')*x/((11+60*x)*(1+f*H*max(0,H/b-1))-Q('9.87')))
    assert peak<Q('.05')
    assert Q('9.89')*Q('.085')/4/(240*Q('.53')*(1-poly(Q('.77'),0,9))-pi**2)<Q('.05')

if __name__=='__main__':
    bad()
    root=Path(__file__).parent
    banks=ast.literal_eval(re.search(r'^banks=(.*)$',(root/'general.py').read_text(),re.M)[1])
    rows=ast.literal_eval(re.search(r'const Bank banks\[\]=(.*?);',(root/'general.cpp').read_text())[1].replace('{','[').replace('}',']'))
    assert [b[:4] for b in banks]==rows
    for b in banks:
        print(b,test(*b,False),test(*b,True))
    print("PASS. Lower margins in millionths for all n >= 160 subject to the stated local inputs.")
