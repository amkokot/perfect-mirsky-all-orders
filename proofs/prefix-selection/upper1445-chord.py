"""Rational small-rank extension of the shared finite chord guard."""
from math import ceil
from fractions import Fraction as Q
assert __debug__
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
    sinc=1-l*l/6+l**4/120
    u=sk*PI*sinc/(R*c*c)
    k=u*(1+u*s*s/(Q('.5')-u))
    assert 0<u<Q('.5') and (PI*sinc/c)**2<Q('10.6')
    assert k/c<Q('.40') and (full or 2*k/c*V<Q('1.12'))
    assert 20*Q('2.4')*V/(8*c)<Q('8.6')
    assert 20*Q('2.4')*V/(10*c)<Q('6.9')
    assert 2*Z*(1+(2*s1/Z)**2/12+(2*s1/Z)**4/(40*(1-(2*s1/Z)**2)))<Q('2.4')
    theta=Q('1.39')-s if h<20 and sk==1 else Q('1.28') if sk!=1 else Q('1.30') if h>=32 else Q('1.27') if h>=25 else Q('1.20')
    assert 2*theta+2*s<Q('2.8') and theta+s<Q('1.5')
    terms=[]
    for i in range(16):
        # The trial subintervals cover [theta,pi]. PL lowers the left endpoint.
        arg=(theta+(PL-theta)*i/16)/2
        upper=theta+(PI-theta)*(i+1)/16
        sn=arg*(1-arg*arg/6+arg**4/120-arg**6/5040)
        terms.append(4*R*sn*sn+((1-upper**2/24)*max(0,PL-upper))**2/(Z-1/(h*V)))
    bad=max(min(terms),4*(theta/2-(theta/2)**3/6)**2*R)
    assert any((Q('.94')-u)*bad>PI**2*Q('1.036')+Q('10.6')*sk**2*(Z-1)/u for u in map(Q,('.30','.2','.15')))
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
