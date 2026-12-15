"""Rational check of the common pair inequality. No external modules."""
from fractions import Fraction as Q
from pathlib import Path
from math import ceil,factorial
import re
assert __debug__
pi=Q('3.141592653590')
def atan(n):
    return sum(Q((-1)**i,(2*i+1)*n**(2*i+1)) for i in range(24))
assert pi-Q('1e-12') < 16*atan(5)-4*atan(239)-Q('1e-26') < pi-Q('2e-26')
assert 16*Q(1,49*5**49)+4*Q(1,49*239**49)<Q('1e-26')
def leg(b):
    assert 0<=b<=Q('.80')
    return 1+b*b/12+b**4/(40*(1-b*b))
def dp(x):
    return Q(ceil(x*10**10),10**10)
assert Q('.70')*pi-Q('.70')**2/2 < 2
assert 4*pi/18<Q('.70')
assert (1+1/Q('1.92'))**2/(1-1/Q('3.7'))<Q('3.2')
assert Q('1.92')**2<Q('3.7') and 1/(2*(1-1/Q('3.7')))<1/Q('1.4')
th=Q('1.30')
assert 2*th+pi/9<Q('3.14') and th+pi/18<Q('1.5')
assert 4*(th/2-(th/2)**3/6)**2>Q('1.45')
assert 9*Q('3.14')**2*(1-th**2/24)**2/Q('1.165')>60

end=Q('2.8')
assert 4*pi/17<Q('.80') and 2*th+2*pi/38<end
assert Q('.80')*end-Q('.80')**2/2<1-sum((-1)**j*end**(2*j)/factorial(2*j) for j in range(9))
assert (pi/(1-(pi/17)**2/2))**2<Q('10.3')
assert 20*Q('2.4')*Q('1.4')/(8*(1-(pi/17)**2/2))<Q('8.6')
for y in map(Q,('.10','.20','.30','.48')):
    assert (Q('.94')-y)*Q('1.45')*17>pi*pi*Q('1.03')+Q('.412')/y
assert Q('.69')**2/(12*(1-Q('.69')**2))<Q('.084')

def prove(R,Z,V,y,tall=False):
    eta,d=Q(".075"),1+1/Q(".075")
    # h >= h rho^2 >= R
    g2=dp(pi/R)
    s=dp(pi/38) if tall else g2
    c=1-s*s/2
    B=4*g2/Z
    p2=4/(Z*leg(B))
    assert 2*Z*leg(B/2)<Q('2.4')
    t0=dp(V*(Z-1/((1+y)*leg((1+y)*2*g2))))
    if tall:
        def extra(x):
            b=x*g2
            assert 0 < b < Q('.80')
            return (Q(1,12)+b*b/(40*(1-b*b)))*x*x*(s*s+(3*s*s+g2*g2+2*g2*s)*(Z-1))
        p2=4/(Z+extra(4/Z))
        t0=dp(V*(Z+extra(2*(1+y))-1/(1+y)))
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
    assert Q('.46')*Q('1.45')*R>pi**2+Q('.3')+22*(Z-1)
    if k*ct<Q('.90'):return k*ct
def audit():
    src=Path(__file__).with_name("prefix1376.cpp").read_text()
    for flag,tag,vs,zs in [
       (False,'tab[][11]={',[1150,1200,1250,1330,1400],range(1015,1166,15)),
       (True,'tall[][6]={',[1100,1150,1200,1250,1270],[1030,1045,1055,1065,1075,1090])
    ]:
        raw=src.split(tag)[1].split('};')[0]
        rows=[list(map(int,r.split(','))) for r in re.findall(r'[{]([0-9,]+)',raw)]
        assert len(rows)==len(vs) and all(len(r)==len(zs) for r in rows)
        checks=[]
        for v,row in zip(vs,rows):
            for z,R in zip(zs,row):
                if R==500:continue
                assert R>=(17 if flag else 18)
                for y in range(120,0,-1):
                    k=prove(R,Q(z,1000),Q(v,1000),Q(y,1000),flag)
                    if k:
                        checks.append((k,v,z,R,y))
                        break
                else:raise AssertionError((v,z,R))
        print('PASS',tag,len(checks),'scalar rectangles, largest k*ct <',dp(max(checks)[0]),'max y',max(x[-1] for x in checks))
if __name__=="__main__":audit()
