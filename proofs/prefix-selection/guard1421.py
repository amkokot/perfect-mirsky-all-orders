"""Exact check for the finite chord comparison and the old rectangles."""
from pathlib import Path
from math import ceil
from fractions import Fraction as Q
import re,sys
assert __debug__
root=Path(__file__).resolve().parent
PI=Q('3.141592653590')
PL=PI-Q('1e-12')
def dp(x):
    return Q(ceil(x*10**10),10**10)
def test(h,R,V,Z,full,y,sk=1):
    # y is a rational trial. All stated constants rounded outwards.
    s=dp(PI/h)
    l=PL/h
    s1=dp(PI/R)
    c=1-s*s/2
    u=sk*PI/(R*c*c)
    k=u*(1+u*s*s/(Q('.5')-u))
    assert 0<u<Q('.5') and (PI/c)**2<Q('10.3')
    assert (full and k/c<Q('.27')) or (k/c<Q('.24') and 2*k/c*V<Q('.56') and (R<17 or k/c<Q('.20')))
    assert 20*Q('2.4')*V/(8*c)<Q('8.6')
    assert 20*Q('2.4')*V/(10*c)<Q('6.9')
    assert 2*Z*(1+(2*s1/Z)**2/12+(2*s1/Z)**4/(40*(1-(2*s1/Z)**2)))<Q('2.4')
    theta=Q('1.28') if sk!=1 else Q('1.30') if h>=32 else Q('1.27') if h>=25 else Q('1.20')
    assert 2*theta+2*s<Q('2.8') and theta+s<Q('1.5')
    assert any((Q('.94')-u)*4*(theta/2-(theta/2)**3/6)**2*R>PI**2*Q('1.036')+Q('10.3')*sk**2*(Z-1)/u for u in map(Q,('.30','.2','.15')))
    assert 9*PL**2*(1-theta**2/24)**2/Z>60
    def extra(x):
        b=x*s1
        assert b<=Q('.8')
        return (Q(1,12)+b*b/(40*(1-b*b)))*x*x*(s*s+(3*s*s+s1*s1+2*s*s1)*(Z-1))
    X=min(Q('.79')/s1,4/Z)
    p2=X*(8-X*(Z+extra(X)))/4/(1-l*l/6+l**4/120)**2
    co=1-2*l*l+2*l**4/3
    ct=2*co+max(0,2+2*co-p2)/y
    limit=Q('.955') if full else Q('.90')
    if k*ct>=limit:return
    top=dp(V*(Z+extra(2*(1+y))-1/(1+y)))
    if not 0<top<Q('.4'):return
    eta=0 if full else Q('.075')
    D=0 if full else 1+1/eta
    for j in range(ceil(h*top)):
        t=Q(j,h)
        q=1-t
        eps=(s/q)**2
        if 4*(1-eps)<Q('3.7'):return
        beta=2-t-V-(1+eta)*V*t/q-eps
        if beta<=0 or 40<=D/q**3:return
        d=t*beta/(q*q+eps*t)
        if d>=y:continue
        H=V*(1+(1+eta)*t/q)
        ca=D/q/(40-D/q**3)
        ce=max(ca,1/Q('2.7'))
        area=(p2-2-y)/2
        m0=(1-H*t-ce*(y-d)+q*(area-(y-d)/Q('1.4')))/2
        if m0<=0 or area<=(y-d)/Q('1.4'):return
        sinc=1-s*s/6
        cm=(1+1/q)**2/(4*sinc*sinc*m0)
        if cm>=3:return
        for r in (d,y):
            if r==0:continue
            ct=max(ct,((H+t/(q*sinc)**2)*t+max((1+PI*t/2)**2,Q('3.2'),ca)*(r-d)+3*cm/(3-cm)*(H*t+ce*(r-d))**2)/r)
        if k*ct>=limit:return
    return k*ct
def angle(h,R,V,Z,full,sk,nu):
    s=dp(PI/h)
    assert h>=28 and R>=11 and 0<sk<1
    assert (4*(Q('.64')-Q('.64')**3/6)**2>Q('1.40'))
    B=Q('1.40')*R/PI**2
    A=1-s*s/2-PI/R
    P=PI/(2*R)
    from math import isqrt
    t=Q(isqrt(ceil(Z/B*10**20))+1,10**10)
    assert t*t>=Z/B and B>1
    T=(t+sk/B)/(1-1/B)
    if not full:
        while T*(Q('14.5')/PI**2-1)<sk+Z/(4*T):T+=Q('.01')
    assert A*T>P and 1-2*nu+(Z-1)*T*T/(A*T-P)<sk*(1-s*s/6)
def audit():
    src=(root/'prefix1421.cpp').read_text()
    old=(root/'prefix1376.cpp').read_text()
    for tag in ('tab[][11]={','tall[][6]={'):
        assert src.split(tag)[1].split('};')[0]==old.split(tag)[1].split('};')[0]
    raw=src.split('extra[][5]={')[1].split('};')[0]
    rows=[list(map(int,r.split(','))) for r in re.findall(r'[{]([0-9,]+)',raw)]
    count=0
    worst=0
    for H,full,v,z,R in rows:
        for h in range(H,40):
            for y in range(20,170):
                value=test(h,R,Q(v,1000),Q(z,1000),full,Q(y,1000))
                if value:
                    count+=1
                    worst=max(worst,value)
                    break
            else:raise AssertionError((H,full,v,z,R,h))
    raw=src.split('balanced[][6]={')[1].split('};')[0]
    more=[list(map(int,r.split(','))) for r in re.findall(r'[{]([0-9,]+)',raw)]
    raw=src.split('middle[][6]={')[1].split('};')[0]
    middle=[list(map(int,r.split(','))) for r in re.findall(r'[{]([0-9,]+)',raw)]
    assert all(r[0]==1 for r in middle)
    for f,v,z,r,sk,nu in more+middle:
        for h in (range(28,40) if [f,v,z,r,sk,nu] in more else [32]):
            vals=[h,r,Q(v,1000),Q(z,1000),f]
            angle(*vals,Q(sk,1000),Q(nu,1000))
            for y in range(20,170):
                value=test(*vals,Q(y,1000),Q(sk,1000))
                if value:
                    count+=1
                    worst=max(worst,value)
                    break
            else:raise AssertionError((h,f,v,z,r,sk))
    rows+=more+middle
    # Supplemental row, only invoked at rank 16 with the R < 17 leakage guard.
    assert test(16,Q('14.35'),Q('1.16'),Q('1.032'),0,Q('.096'))
    assert len(rows)==103 and count==1022 and dp(worst)<=Q('.954995211')
    print('PASS',len(rows),'rectangles',count,'individual ranks',dp(worst))
if __name__=='__main__':audit()

