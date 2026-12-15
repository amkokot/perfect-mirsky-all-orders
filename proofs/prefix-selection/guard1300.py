"""Rational check of the common pair inequality. No external modules."""
from fractions import Fraction as Q
from pathlib import Path
from math import ceil, factorial
import re
assert __debug__
pi=Q('3.141592653590')
def atan(n):
    return sum(Q((-1)**i,(2*i+1)*n**(2*i+1)) for i in range(24))
assert pi-Q('1e-12') < 16*atan(5)-4*atan(239)-Q('1e-26') < pi-Q('2e-26')
assert 16*Q(1,49*5**49)+4*Q(1,49*239**49)<Q('1e-26')
def leg(b):
    assert 0<=b<=Q('.8')
    return 1+b*b/12+b**4/(40*(1-b*b))
def dp(x):
    return Q(ceil(x*10**10),10**10)
th=Q('1.22')
assert 2*th+pi/9<Q('2.80') and th+pi/18<Q('1.5')
assert Q('.8')*Q('2.8')-Q('.8')**2/2 < 1-sum((-1)**j*Q('2.8')**(2*j)/factorial(2*j) for j in range(9))
assert Q('.70')*pi-Q('.70')**2/2 < 2
assert 4*(th/2-(th/2)**3/6)**2>Q('1.30')
assert 9*3**2*(1-th**2/24)**2/Q('1.165')>60
assert (1+1/Q('1.92'))**2/(1-1/Q('3.7'))<Q('3.2')
assert Q('1.92')**2<Q('3.7') and 1/(2*(1-1/Q('3.7')))<1/Q('1.4')
def prove(R,Z,V,y,full=False):
    eta,d=(0,0) if full else (Q(".075"),1+1/Q(".075"))
    # h >= h rho^2 >= R
    g2=dp(pi/R)
    s=dp(pi/60) if full else g2
    c=1-s*s/2
    B=4*g2/Z
    p2=4/(Z*leg(B))
    assert 2*Z*leg(B/2)<Q('2.4')
    t0=dp(V*(Z-1/((1+y)*leg((1+y)*2*g2))))
    if not 0<t0<Q('.4') or 40<=d/(1-t0)**3:return
    eps=(s/(1-t0))**2
    if 4*(1-eps)<Q('3.7'):return
    def bb(t):return 2-t-V-(1+eta)*V*t/(1-t)-eps
    def test(t):return t*bb(t)>y*((1-t)**2+eps*t)
    if bb(t0)<=0:return
    a=t0
    if test(t0):
        lo=Q(0)
        for _ in range(12):
            b=(lo+a)/2
            if test(b):a=b
            else:lo=b
        assert test(a) and test(t0)
    q=1-a
    H=V*(1+(1+eta)*a/q)
    ca=d/q/(40-d/q**3)
    ce=max(H/bb(a),ca,1/Q('2.7'))
    area=(p2-2-y)/2
    m0=(1-ce*y+q*(area-(a+1/Q('1.4'))*y))/2
    if m0<=0 or area<=(a+1/Q('1.4'))*y:return
    sinc=1-s*s/6
    cm=(1+1/q)**2/(4*sinc**2*m0)
    if cm>=3:return
    add=3*cm/(3-cm)*y
    ct=max(2+(4-p2)/y,Q('3.2')+add/Q('2.7')**2,(1+pi*a/2)**2,
           ca+add*ca**2,(H+a/(q*sinc)**2)/bb(a)+add*(H/bb(a))**2)
    u=pi/(R*c**2)
    assert 0<u<Q('.5')
    k=u*(1+u*s*s/(Q('.5')-u))
    assert k/c<Q('.20') and 20*Q('2.4')*V/(10*c)<Q('6.9')
    assert (pi/c)**2/Q('.48')<22
    assert Q('.46')*Q('1.30')*R>pi**2+Q('.3')+22*(Z-1)
    if k*ct<(Q('.97') if full else Q('.90')):return k*ct
def fullcheck():
    for R,V in [(21,"1.15"),("24.15","1.20"),("25.2","1.25")]:
        t=[(k,i) for i in range(1,151) if (k:=prove(Q(R),Q('1.09'),Q(str(V)),Q(i,1000),True))]
        assert t,(V,R)
        print('full',R,V,dp(min(t)[0]),min(t)[1])
def audit():
    src=Path(__file__).with_name('prefix1300.cpp').read_text()
    raw=src.split('tab[][11]={')[1].split('};')[0]
    rows=[list(map(int,r.split(',')))for r in re.findall(r'\{([0-9,]+)',raw)]
    assert len(rows)==5 and all(len(r)==11 for r in rows)
    checks=[]
    for v,row in zip([1150,1200,1250,1330,1400],rows):
        for j,R in enumerate(row,1):
            if R==500:continue
            assert R>=18
            for y in range(100,0,-1):
                k=prove(R,1+Q(15*j,1000),Q(v,1000),Q(y,1000))
                if k:
                    checks.append((k,v,j,R,y))
                    break
            else:raise AssertionError((v,j,R))
    print('PASS',len(checks),'scalar rectangles, largest k*ct <',dp(max(checks)[0]))
if __name__=='__main__':audit();fullcheck()
