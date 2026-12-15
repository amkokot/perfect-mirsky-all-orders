"""Uniform scalar check for the shifted pair argument. Python stdlib only.
Rational bounds, no imports from the inherited evaluator or local kernel.
The tests retain separate constants for the ten classes.
"""
from fractions import Fraction as Q
from math import isqrt, comb, factorial
from pathlib import Path
import sys,tempfile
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
    assert 0<=x<=Q("1.4")
    return sum((-1)**i*x**(2*i+k)/factorial(2*i+k) for i in range(count))
def sinc(x):return dn(poly(x,1,10)/x)
def sine(x):return dn(poly(x,1,10))
def sin_up(x):return up(poly(x,1,11))
def cosine(x):return dn(poly(x,0,10))
def tan_up(x):return up(sin_up(x)/cosine(x))
def asin(x):
    assert 0<=x<=Q('.80')
    return up(sum(Q(comb(2*i,i),(2*i+1)*4**i)*x**(2*i+1) for i in range(39))+x**79/(1-x*x))
def log_bound(t):
    x=sin_up(t)**2
    assert 0<x<1
    return up((sum(x**i/(2*i+1) for i in range(100))+x**100/(1-x))/2)


def core(n,h,R,U,W,mode,th0=80,y0=75,t0=18,t1=12,weight=30,full=False,details=False,k=15,kz=41,dt0=74,branch=0):
    if mode in (9,13,14,15,16):k=Q(k,1000)
    assert k>=10 and kz>=28 and 0<dt0<100
    rho,Z,V,th=Q(R,1000),Q(U,1000),Q(W,1000),Q(th0,100)
    cut=min(1,max(Q('.755'),rho+Q('.015')))
    if branch==1:rho=cut
    assert h>=12 and n>=22 and 0<rho<=1 and Z>=1 and V>=1
    assert 55<=th0<=130 and mode in (1,2,3,4,5,6,7,8,9,10,12,13,14,15,16)
    if mode==10:n=h
    X,L,zz=[None,(Q(8),Q('4.1'),Q('.373')*n),(Q(6),14,Q('3.5')*n*n/80),(Q(6),3,Q('3.5')*n*n/80),(Q(3),7,Q('3.5')*n*n/80),(Q(6),14,Q('3.5')*n*n/80),(Q(8),5,Q('.39')*n),(Q('6.6'),4,Q('.2')*n*n),(Q('3.15'),2,Q('.08')*n*n),((Q('4.6') if h<=15 else Q(4)),(Q('1.5') if h==13 else Q('6.5')),(Q('.09') if h==13 else Q('.07'))*n*n),(Q(8),5,Q('.42')*n),None,(Q('8'),Q('4.1'),Q('.30')*n),(Q('4.5'),2,Q('.28')*n*n),((Q('5.35') if h==13 else Q('5.2')),Q('6.5'),Q('.15')*n*n),(Q('6.6'),4,Q('.20')*n*n),(Q('5.2'),Q('4.5'),Q('.15')*n*n)][mode]
    dt,y,t,a=Q(dt0,100),Q(y0,1000),Q(t0,100),Q(t1,100)
    M=Q(weight,10)
    s=pi/h
    g=2*s
    assert 0<y<Q('.3') and 0<a<=t<Q('.4')
    aa=asin(pi/(h*rho))
    cs=up((1+tan_up(aa)**2/2)*pi**2)
    assert rho>pi**2/(2*h) and th>aa and k>cs
    # actual probability bound
    w=(Z-1)/4
    leak=0
    for v0,v1 in [(0,80),(80,88),(88,93),(93,97),(97,100)]:
        w1=w if v0==0 else min(w,(sqrt(sqrt(V))-lower_sqrt(Q(v0,100)))**2/Q(v0,100))
        if not branch and Q(v0,100)>cut:continue
        mu=Q(v1,100) if branch else min(cut,Q(v1,100))
        leak=max(leak,up(cs*w1/((k+kz*4*w1)/mu-pi**2)))
    denom=2*h*rho*(1-poly(th-aa,0,11))-pi**2
    if h<=14 or mode==1:
        assert th-aa>=pi/h
        gap=(pi-Q('1e-12')-th+aa)/(h-1)
        denom+=2*h*rho*(h-1)*(1-poly(gap,0,11))
    denom=min(denom,rho*sinc((th+aa)/2)**2*9*(pi-Q("1e-12"))**2-pi**2)
    assert denom>0
    p=max(0 if full else leak,up(cs*w/denom))
    q=1-p
    assert 0<q<=1
    # Supporting lines for the circular loss
    assert 2*th+g<=Q("2.94")
    cap=Q('.85') if mode==1 and 2*th+g<=Q('2.67') else Q('.84') if mode==1 and 2*th+g<=Q('2.71') else Q('.83') if mode==1 and 2*th+g<=Q('2.75') else Q('.817') if 2*th+g<=Q('2.80') else Q('.795') if 2*th+g<=Q('2.88') else Q('.78')
    def leg(u):
        assert u<=cap
        return up(1+u**2/12+u**4/40+5*u**6/448+7*u**8/(1152*(1-u*u)))
    chi=dn(1/leg(g/rho**2))
    b=2*g/(Z*rho**2)
    b=min(b,cap)
    i2=1/rho**2
    m3=1+(Z-1)*(3+i2*(2+i2))
    corr=1+(leg(b)-1)*min(1,m3/(Z*i2**2))
    chi2=dn(1/corr)
    slope=min(2*chi2/Z,cap*rho**2/g)
    p2=dn(4*slope-slope**2*Z*corr)
    if cap>Q('.817'):
        b=min(Q('.817'),2*g*i2/Z)
        alt=1+(leg(b)-1)*min(1,m3/(Z*i2**2))
        d=min(2/(Z*alt),Q('.817')*rho**2/g)
        palt=dn(4*d-d**2*Z*alt)
        if palt>p2:p2,slope=palt,d
    if mode in (1,15,16) and i2>Z:
        a0=(i2-Z)/(i2-1)
        w0=(1-a0)/(i2-a0)
        d=min(Q('1.86'),cap/(g*i2))
        cost=(1-w0)*a0**2*leg(g*d*a0)+w0*i2**2*leg(g*d*i2)
        palt=dn(4*d-d**2*cost)
        if palt>p2:p2,slope=palt,d
    assert p2>=3
    amin=Q('.108') if h<20 else Q('.081')
    if h<=15 or mode==1 or mode>=15:amin=4*sine((pi-Q('1e-12'))/h)**2
    if mode==10:
        assert full and h>=n
        n=h
        amin=4*sine((pi-Q('1e-12'))/h)**2
    far=up(2-amin+max(0,4-amin-(1+amin/12)*p2)/y)
    # Auxiliary rotation for the far comparison, exact heights only.
    extra=None
    aux=[]
    if (h<=15 or mode==1 or mode>=15) and i2>Z and h<=22:
        c0=(i2-Z)/(i2-1)
        p0=(1-c0)/(i2-c0)
        for frac in [60,75,47,90]:
            f=Q(frac,100)
            u=f*g
            B=Q('.85') if 2*th+u<=Q('2.67') else Q('.84') if 2*th+u<=Q('2.71') else Q('.83') if 2*th+u<=Q('2.75') else Q('.817') if 2*th+u<=Q('2.80') else Q('.795') if 2*th+u<=Q('2.88') else Q('.78')
            D=min(sine(g+u)/Z,B/i2)
            def dual(w):
                assert w<=B
                return up(1+sum(Q(2*comb(2*j,j),(2*j+1)*(2*j+2)*4**j)*w**(2*j) for j in range(1,13))+Q(2*comb(26,13),27*28*4**13)*w**26/(1-w*w))
            value=dn(2*D*(g+u-Q("2e-12"))-D*D*((1-p0)*c0*c0*dual(D*c0)+p0*i2*i2*dual(D*i2)))
            # cost T_u - a_u - a cos u
            a_hi=4*sin_up(s)**2
            dif=dn(value-4*sin_up(u/2)**2-a_hi*(1-2*sine((u-Q("1e-12"))/2)**2))
            if dif<=0:continue
            base=up(sin_up(g+u)/sine(u-Q("1e-12")))
            rest=up(2-amin/2-sine(g-Q("1e-12"))*dif/(sin_up(u)*a_hi))
            alt=up(base+max(0,rest)/y)
            # Saved expense on cycles omitted by the winding one
            b_lo=2*sine((u-Q("1e-12"))/2)
            saving=dn(2*D*(b_lo-u)+max(0,D-b_lo*V)**2/V)
            if saving>0:
                cut=dn(sine(g-Q("1e-12"))*saving/(sin_up(u)*a_hi))
                aux.append((base,rest,cut))
            if extra is None or alt<extra[0]:extra=alt,base,max(0,rest)
        if extra is not None:far=min(far,extra[0])
    many=1
    assert 1+y<2*chi/Z
    Zc=Z-t/V
    assert Zc>0 and (1+y)*Zc*leg(g/(Zc*rho**2))<1
    z=1-t
    gl=pi/(h*z)
    eps=up(2-2*gl/tan_up(gl))
    assert 0<eps<Q('.1') and 4*cosine(gl)**2>Q('3.60')
    assert (1+1/lower_sqrt(Q('3.60')))**2/(1-1/Q('3.60'))<Q('3.3')
    eta=Q('.05') if mode in (1,4,5,8,9,12,13,14,15,16) else Q('.02')
    lam=56 if mode in (1,4,5,8,9,12,13,14,15,16) else 200
    assert lam-(1+1/eta)/z**3>1
    if full:eta=0
    def bb(v):return 2-v-V-(1+eta)*V*v/(1-v)-eps
    assert bb(t)>0
    pen=(1+amin/12)*max(0,slope-V)**2/V-amin*V/12
    floor=y
    if a<t:
        intervals=[(a+step*(t-a)/4,a+(step+1)*(t-a)/4) for step in range(4)]
        if h<=15 or mode==1 or mode>=10:intervals=[(Q(u,h),Q(u,h)) for u in range(1,h) if a<=Q(u,h)<t]
        for lo,hi in intervals:
            threshold=min(x*bb(x)/((1-x)**2+eps*x) for x in (lo,hi))
            cutZ=Z-lo/V
            threshold=max(threshold,dn(1/(cutZ*leg(g/(cutZ*rho**2)))-1))
            floor=min(floor,threshold)
            middle=up(2-amin+max(0,4-amin-(1+amin/12)*p2-min(lo*pen,hi*pen))/threshold)
            if extra is not None:middle=min(middle,up(extra[1]+extra[2]/threshold))
            for base0,rest0,cut0 in aux:
                middle=min(middle,up(base0+max(0,rest0-lo*cut0)/threshold))
            far=max(far,middle)
    # t' <= a. Joint spending on the constant modes and all omitted modes.
    if h<=15 or mode==1 or mode>=10:a=max(Q(u,h) for u in range(h) if Q(u,h)<a)
    qa=1-a
    ca=0 if full else up((1+1/eta)/qa/(lam-(1+1/eta)/qa**3))
    ct0=up(max(1/bb(0), (qa**2+eps*a)/bb(a)))
    ce=up(max(V*(1+(1+eta)*a/qa)*ct0,ca,Q(1)/Q('2.60')))
    area=dn(((1+amin/12)*p2-2-y+amin/2)/2)
    m0=dn((1-ce*y+qa*(area-(a+1/Q('1.4'))*y))/2)
    assert area>(a+1/Q('1.4'))*y and m0>0
    cm=up((1+1/qa)**2/(4*sinc(s)**2*m0))
    assert 0<cm<M
    # Allocate the negative first-mode correction to each Fourier charge.
    add=up(cm*M/(M-cm)*y)
    near=up(max(Q(3)-amin+add/Q('2.60')**2,(1+pi*a/2)**2,
                ca+add*ca**2,ct0*(V*(1+(1+eta)*a/qa)+a/(qa*sinc(s))**2)+add*(V*(1+(1+eta)*a/qa)*ct0)**2))
    ct=max(near,many,far)
    cb=up(max(1+1/floor,1+2*ce))
    kp=k+kz*(Z-1)
    r=lower_sqrt(1-X/n**2)
    e0=sqrt(p*X/(n*q))
    es=sqrt(p*X/q)/n
    v=up(Z*X/(n*n*q*r*sinc(th/2)**2))
    b0=1-v/2
    angle=up(th+2*s+asin(up(e0/(r*rho)))+sqrt(v)/b0)
    assert b0>Q('.99') and angle<Q('2.5') and r>Q('.99')
    m=max(r*rho-e0,(r*rho-p*sqrt(V))/q)
    assert m>0
    G=up(2*Z/chi)
    assert zz>G/2
    rate=Q(int(mode==1)*40+int(mode==9)*70+int(mode==12)*40+int(mode in (13,14))*75+int(mode>=15)*65,100) if not full else 0
    Hv=(V+max(0,1-Q(k,h)/(1+rate)))/2 if mode==1 else V
    F=up(M*G*(1 if full else (2+(1+rate)*Hv*n/Q(2*k)))/(zz*(zz if mode in (1,6,10,12) else zz-G/2)))
    spread=sqrt(1-b0*b0)/b0
    offset=(spread+sqrt(spread**2+4*(rho-m)/((rho+m)*b0*b0)))/2
    assert th+asin(up(min(e0,p*sqrt(V))/(r*rho)))<=Q('1.57')
    C=up(Q('0.5')*min(1+(spread+offset)**2,rho/(m*b0*b0))/(2*rho*rho*b0))
    sh=2*tan_up(s)
    ch0=cosine(s)
    A=up(sh*C*F/ch0)
    Mc=up((h*tan_up(s))**2/((1-dt)*ch0**2*(r-es)**2))
    assert Mc<kz and r-e0/rho-2*es>0 and sh/(2*rho**2*(r-e0/rho-2*es)**2)<1
    assert dt>2*A/q+rate and th>s
    la=up(1/(1-sqrt(v)-g*g))
    assert 0<la<2 and sh*la/2<1 and s**2*h**2<10
    F0=up(M*G/(zz*(zz if mode in (1,6,10,12) else zz-G/2)))
    S=sh*C*(2*ct+cb*F0)
    beta=th-s
    rem=pi-Q("1e-12")-beta
    Zr=Z-(1/(h*V) if h<=15 or mode==1 else 0)
    assert beta>0 and rem/(h*Zr*rho**2)<Q('.5') and h*rho**2*sine(beta)>rem/Zr
    lowY=min(4*rho*rho*h*sine(beta/2)**2+rem**2/(Zr*leg(rem/(h*Zr*rho**2))),9*(pi-Q("1e-12"))**2*sinc((th+s)/2)**2/Z)
    rn=(dt-2*A/q)*lowY-pi**2-Mc*(Z-1)-20*A/q
    rl=k-pi**2-20*A/q-(1+rate)*kp*(lam//2)*G*Hv*(Q(L,n*k))**2/ch0-2*Hv*h*sh/ch0*C*F
    if details:return [S,rn,rl,p,p2,ct,near,far,many,ce,cm,F,C]
    assert S<1 and rn>0 and (full or rl>0),(h,mode,float(S),float(rn),float(rl))
    return [(v*10**6)//1 for v in (1-S,rn,rl)]

def test(*args):
    return list(map(min,zip(core(*args,0),core(*args,1))))


import subprocess,math,hashlib
def run(cases,rows,exe=None,last=8,detail=0):
    head=str(len(rows))+'\n'+''.join(' '.join(str(row[i]) for i in [0,1,2,3,4,5,11,13,14])+'\n' for row in rows)
    todo=[(*c,0) for c in cases]
    digest=hashlib.sha256()
    paid=0
    for level in range(last+1):
        T=2**level
        inputs=[]
        for n,d,e,i in todo:
            bins,step=1,0
            if level>=3 and d<=15 or level>=6:
                step=2000 if d<=6 else 5000
                if level>=8 and d<=6:step=1000
                if level>=10:bins,step=2,500 if d<=6 else 5000
                if level>=11:bins=3
                if level>=12:bins=4
            inputs.append((n,d,e,i,i+1,T,bins,step,0))
        data=head+''.join(' '.join(map(str,row))+'\n' for row in inputs)
        lines=subprocess.check_output([exe],input=data,text=True).splitlines()
        assert len(lines)==len(todo)
        todo=[];bad=[]
        for w,line in zip(inputs,lines):
            v=list(map(int,line.split()))
            assert len(v)==15 and v[:6]==list(w[:6]) and v[6] in (0,1)
            n,d,e,i=w[:4]
            if v[6]:
                assert v[7]>n and v[8]==0 or 12<=v[7]<=n and v[8]==n
                paid+=1
                digest.update((line+'\n').encode())
            else:
                bad.append(v)
                todo.extend([(n,d,e,2*i),(n,d,e,2*i+1)])
        if T>=256 and bad:print('step',T,len(lines),len(bad),[r[3] for r in bad[:8]],flush=True)
        if not todo:break
        if len(todo)>50000 or (len(todo)>2500 and level>=6):break
    print(len(cases),paid,len(bad),len(set(tuple(t[:3]) for t in bad)),digest.hexdigest()[:12],flush=True)
    return bad,paid,digest.hexdigest()
def chambers(first,last,d0=2,d1=150):
    groups={}
    for n in range(first,last+1):
        for d in range(d0,min(n,d1)):
            for e in range(max(n+1-d,d+1),n+1):
                if math.gcd(d,e)==1:groups[d,e,n//d if d>=16 else n]=n
    return [(n,d,e) for (d,e,_),n in groups.items()]
def short(b,limit=20):
    dd={}
    for v in b:
        dd.setdefault((v[0],v[1],v[2]),v)
    for k,v in list(dd.items())[:limit]:
        print(*k,v[3],v[5],v[7],v[8],*(x//10**9 for x in v[9:13]))
# n,h,rho,Z,V,class,theta,y,t0,t1,M,full,details,k,kz,dt
rows=[
    [22,21,780,1030,1110,1,120,140,20,13,32,0,0,19,61,80],
    [22,22,850,1020,1150,1,120,105,16,13,41,0,0,20,41,74],
    [22,22,850,1020,1220,1,113,105,16,10,41,0,0,14,45,75],
    [22,22,803,1037,1155,1,123,130,20,13,36,0,0,14,45,75],
    [22,22,800,1037,1146,1,123,130,20,13,36,0,0,14,45,75],
    [22,22,797,1037,1137,1,124,130,20,13,36,0,0,14,45,75],
    [22,22,794,1037,1128,1,124,130,20,13,36,0,0,14,45,75],
    [22,22,791,1037,1119,1,125,130,20,13,32,0,0,14,45,75],
    [22,22,799,1033,1170,1,123,130,20,13,41,0,0,14,45,75],
    [22,22,798,1034,1167,1,123,130,20,13,36,0,0,14,45,75],
    [22,22,797,1034,1164,1,123,130,20,13,36,0,0,14,45,75],
    [22,22,796,1034,1161,1,123,130,20,13,36,0,0,14,45,75],
    [22,22,785,1035,1128,1,125,130,20,13,32,0,0,14,45,75],
    [22,22,784,1035,1125,1,125,130,20,13,32,0,0,14,45,75],
    [22,22,783,1035,1122,1,125,130,20,13,32,0,0,15,49,76],
    [22,22,779,1034,1110,1,125,135,20,13,32,0,0,15,49,76],
    [22,22,794,1035,1158,1,124,130,20,13,32,0,0,14,45,75],
    [22,22,793,1036,1155,1,124,130,20,13,32,0,0,14,45,75],
    [22,22,792,1036,1152,1,124,130,20,13,32,0,0,14,45,75],
    [22,22,791,1036,1149,1,124,130,20,13,32,0,0,14,45,75],
    [22,22,790,1036,1146,1,125,130,20,13,32,0,0,14,45,75],
    [22,22,789,1036,1143,1,125,130,20,13,32,0,0,14,45,75],
    [22,22,788,1036,1140,1,125,130,20,13,32,0,0,14,45,75],
    [22,22,787,1036,1137,1,125,130,20,13,32,0,0,14,45,75],
    [22,22,786,1036,1134,1,125,130,20,13,32,0,0,14,45,75],
    [22,22,780,1035,1116,1,125,135,20,13,32,0,0,15,49,76],
    [22,22,779,1035,1113,1,125,135,20,13,32,0,0,16,52,77],
    [22,22,776,1034,1104,1,125,140,21,13,32,0,0,16,52,77],
    [22,22,775,1034,1101,1,125,140,20,13,32,0,0,18,57,79],
    [22,22,769,1031,1083,1,127,140,20,14,32,0,0,14,45,75],
    [22,22,784,1036,1127,1,125,130,20,13,32,0,0,15,49,76],
    [22,22,782,1036,1121,1,125,130,20,13,32,0,0,15,49,76],
    [22,22,780,1036,1115,1,125,135,20,13,32,0,0,16,52,77],
    [22,22,778,1035,1109,1,125,130,20,13,32,0,0,16,52,77],
    [22,22,770,1031,1085,1,127,135,19,14,32,0,0,14,45,75],
    [22,22,768,1029,1079,1,127,135,19,14,32,0,0,14,45,75],
    [22,22,784,1037,1124,1,125,130,20,13,32,0,0,15,49,76],
    [22,22,783,1037,1121,1,125,135,21,13,32,0,0,15,49,76],
    [22,22,782,1037,1118,1,125,135,21,13,32,0,0,16,52,77],
    [22,22,781,1037,1115,1,125,135,21,13,32,0,0,16,52,77],
    [22,22,780,1037,1112,1,125,135,20,13,32,0,0,18,57,79],
    [22,22,779,1037,1109,1,125,135,20,13,32,0,0,18,57,79],
    [22,22,880,1019,1230,12,120,110,17,13,41,1,0,15,45,75],
    [22,22,830,1025,1200,12,120,110,17,13,32,1,0,15,45,75],
    [22,22,810,1030,1230,1,120,105,18,13,41,1,0,15,45,75],
    [22,22,795,1036,1210,1,120,115,20,13,32,1,0,15,45,75],
    [22,22,790,1040,1190,1,120,115,20,13,32,1,0,15,45,75],
    [22,22,770,1044,1140,1,120,140,22,13,32,1,0,15,45,75],
    [22,22,820,1030,1240,1,120,105,18,13,41,1,0,14,45,75],
    [22,22,790,1035,1220,1,120,105,19,13,32,1,0,14,45,75],
    [22,22,780,1037,1200,1,120,115,20,13,32,1,0,14,45,75],
    [22,22,782,1041,1180,1,120,125,21,13,32,1,0,14,45,75],
    [22,22,780,1040,1170,1,120,125,21,13,32,1,0,14,45,75],
    [22,22,775,1043,1160,1,120,140,23,13,32,1,0,14,45,75],
    [22,22,755,1040,1110,1,120,155,23,13,32,1,0,14,45,75],
    [22,22,743,1033,1070,1,120,140,20,16,32,1,0,14,45,75],
    [22,21,810,1028,1210,1,120,105,18,13,41,0,0,14,45,75],
    [22,21,800,1033,1200,1,120,105,19,13,32,0,0,14,45,75],
    [22,22,793,1039,1200,1,120,115,20,13,32,1,0,14,45,75],
    [22,22,785,1042,1180,1,120,125,21,13,32,1,0,14,45,75],
    [22,22,782,1043,1170,1,120,140,23,13,32,1,0,14,45,75],
    [22,22,779,1044,1160,1,120,140,23,13,32,1,0,14,45,75],
    [22,22,776,1044,1150,1,120,140,22,13,32,1,0,14,45,75],
    [22,22,772,1044,1145,1,120,140,22,13,32,1,0,14,45,75],
    [22,22,765,1044,1135,1,120,155,24,13,32,1,0,14,45,75],
    [22,22,760,1043,1125,1,120,155,24,13,32,1,0,14,45,75],
    [22,22,756,1041,1115,1,120,155,23,13,32,1,0,14,45,75],
    [22,22,750,1038,1100,1,120,155,23,13,32,1,0,14,45,75],
    [22,22,760,1044,1095,1,120,155,23,13,32,1,0,14,45,75],
    [22,22,758,1043,1090,1,120,155,23,13,32,1,0,14,45,75],
    [22,22,755,1042,1090,1,120,155,23,13,32,1,0,14,45,75],
    [22,22,751,1040,1080,1,120,155,22,13,32,1,0,14,45,75],
    [22,22,749,1039,1080,1,120,155,22,13,32,1,0,14,45,75],
    [22,22,747,1037,1070,1,120,140,21,16,32,1,0,14,45,75],
    [22,22,745,1035,1060,1,120,140,20,16,32,1,0,14,45,75],
    [22,22,742,1032,1050,1,120,140,20,13,32,1,0,14,45,75],
    [22,22,774,1045,1140,1,120,140,22,13,32,1,0,14,45,75],
    [22,22,770,1045,1130,1,120,140,22,13,32,1,0,14,45,75],
    [22,22,767,1045,1120,1,120,155,24,13,32,1,0,14,45,75],
    [22,22,765,1045,1110,1,120,155,23,13,32,1,0,14,45,75],
    [22,22,761,1045,1100,1,120,155,23,13,32,1,0,14,45,75],
]
def check(lo,hi):
    print("range",lo,hi,flush=True)
    for row in rows:
        assert hi==22 and row[1]<=hi and row[0]==22==lo and row[11] in (0,1) and row[12]==0
    margins=[test(*r) for r in rows]
    print("guards",len(rows),min(x[0] for x in margins),min(x[1] for x in margins),min(x[2] for r,x in zip(rows,margins) if not r[11]),flush=True)
    with tempfile.TemporaryDirectory() as tmp:
        exe=str(Path(tmp)/'proof')
        src=Path(__file__).with_suffix('.cpp')
        for f in [src,Path(__file__)]:print(f.name,hashlib.sha256(f.read_bytes()).hexdigest(),flush=True)
        subprocess.run(['g++','-std=c++17','-Wall','-O2','-fsanitize=undefined','-fno-sanitize-recover=all',str(src),'-o',exe],check=True)
        allpairs=chambers(lo,hi)
        import json
        total=sum(math.gcd(a,b)==1 for b in range(2,lo+1) for a in range(1,b))
        assert len(allpairs)+1==(total+1)//2
        old=chambers(23,23)
        reused=[(22,d,e) for _,d,e in old if e<=22]
        assert len(reused)==64 and all((23//d)==(22//d) for _,d,e in reused)
        assert len(allpairs)==74 and set(reused)<=set(allpairs)
        allpairs=sorted(set(allpairs)-set(reused))
        assert allpairs==[(22,d,23-d) for d in range(2,12)]
        allpairs=[v for v in allpairs if v[1] in [2]]
        assert allpairs==[(22,2,21)]
        print('requested pairs',len(allpairs),flush=True)
        stamps=[hashlib.sha256(f.read_bytes()).hexdigest() for f in (src,Path(__file__))]
        def joined(records):
            assert len(records)==len(allpairs)
            assert all(r["pin"]==stamps for r in records)
            assert sorted(tuple(r["pair"]) for r in records)==sorted(allpairs)
            assert all(r["paid"]>0 and not r["residual"] for r in records)
            summary=json.dumps(sorted(records,key=lambda r:r["pair"]),sort_keys=True)
            print('requested-pass',lo,len(records),sum(r["paid"] for r in records),hashlib.sha256(summary.encode()).hexdigest(),flush=True)
        args=sys.argv[1:]
        if args and args[0]=='join':
            assert len(set(args[1:]))==len(args)-1
            joined([json.loads(l[8:]) for name in args[1:] for l in Path(name).read_text().splitlines() if l.startswith('receipt ')])
            return
        assert len(args) in (0,2)
        shard,count=map(int,args or [0,1])
        assert 0<=shard<count<=len(allpairs)
        todo=allpairs[shard::count]
        records=[]
        for pair in todo:
            print("pair",*pair,flush=True)
            b,paid,digest=run([pair],rows,exe,last=15)
            res=[v[3:6] for v in b]
            r=dict(pair=pair,pin=stamps,paid=paid,digest=digest,residual=res)
            records.append(r)
            print("receipt "+json.dumps(r,separators=(',',':')),flush=True)
        if count==1:joined(records)
        else:
            assert all(not r["residual"] for r in records)
            print("subset",shard,count,len(records),flush=True)
if __name__=='__main__':check(22,22)
