"""Uniform scalar check for the shifted pair argument. Python stdlib only.
Rational bounds, no imports from the inherited evaluator or local kernel.
The tests retain separate constants for the three classes.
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
    assert 0<=x<=1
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


def test(n,h,R,U,W,mode,th0=80,y0=75,t0=18,t1=12,weight=30,full=False,details=False,k=15,kz=41,dt0=74):
    assert k>=10 and kz>=28 and 0<dt0<100
    rho,Z,V,th=Q(R,1000),Q(U,1000),Q(W,1000),Q(th0,100)
    assert h>=38 and n>=50 and 0<rho<=1 and Z>=1 and V>=1
    assert 68<=th0<=99 and mode in (1,2,3)
    X,L,zz=[None,(Q(8),5,Q('.31')*n),(Q(6),14,Q('3.8')*n*n/80),(Q(6),3,Q('3.8')*n*n/80)][mode]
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
    leak=up(cs*w/(k+kz*4*w-pi**2))
    denom=2*h*rho*(1-poly(th-aa,0,11))-pi**2
    assert denom>0
    p=max(0 if full else leak,up(cs*w/denom))
    q=1-p
    assert 0<q<=1
    # Supporting lines for the circular loss
    assert 2*th+g<Q('2.25')
    def leg(u):
        assert u<=Q('.77')
        return up(1+u**2/(12*(1-u*u)*lower_sqrt(1-u*u)))
    ch=sinc(th)**2
    chi=dn(1/leg(g/rho**2))
    chi2=dn(1/leg(2*g/(Z*rho**2)))
    p2=4*chi2/Z
    assert p2>=3 and ch/Z>=Q('.625')
    far=up(2+(4-p2)/y)
    many=up((Z/ch)*p2/(p2-2))
    assert 1+y<2*chi/Z
    Zc=Z-t/V
    assert Zc>0 and (1+y)*Zc*leg(g/(Zc*rho**2))<1
    z=1-t
    gl=pi/(h*z)
    eps=up(2-2*gl/tan_up(gl))
    assert 0<eps<Q('.01') and 4*cosine(gl)**2>Q('3.9')
    assert (1+1/lower_sqrt(Q('3.9')))**2/(1-1/Q('3.9'))<Q('3.1')
    eta=Q('.02')
    lam=200
    assert lam-(1+1/eta)/z**3>1
    def bb(v):return 2-v-V-(1+eta)*V*v/(1-v)-eps
    assert bb(t)>0
    if a<t:
        for b in a,t: assert b*bb(b)>y*((1-b)**2+eps*b)
    # t' <= a. Joint spending on the constant modes and all omitted modes.
    qa=1-a
    ca=up((1+1/eta)/qa/(lam-(1+1/eta)/qa**3))
    ct0=up(1/bb(a))
    ce=up(max(V*(1+(1+eta)*a/qa)*ct0,ca,Q(1)/Q('2.9')))
    main=up(max(Q('3.1'),(1+pi*a/2)**2,ca,ct0*(V*(1+(1+eta)*a/qa)+a/(qa*sinc(s))**2)))
    area=dn((p2-2-y)/2)
    m0=dn((1-ce*y+qa*(area-(a+1/Q('1.4'))*y))/2)
    assert area>(a+1/Q('1.4'))*y and m0>0
    cm=up((1+1/qa)**2/(4*sinc(s)**2*m0))
    assert 0<cm<M
    near=up(main+cm*M/(M-cm)*ce**2*y)
    ct=max(near,many,far)
    cb=up(max(1+1/y,1+2*ce))
    kp=k+kz*(Z-1)
    r=lower_sqrt(1-X/n**2)
    e0=sqrt(p*X/(n*q))
    es=sqrt(p*X/q)/n
    v=up(Z*X/(n*n*q*r*sinc(th/2)**2))
    b0=1-v/2
    angle=up(2*th+asin(up(e0/(r*rho)))+sqrt(v)/b0)
    assert b0>Q('.99') and angle<2 and r>Q('.99')
    m=r*rho-e0
    assert m>0
    G=up(2*Z/chi)
    assert zz>G/2
    F=up(M*G*(1 if full else (1+V*n/Q(2*k)))/(zz*(zz-G/2)))
    C=up(log_bound(angle/2)/(2*m*m*b0**3))
    sh=2*tan_up(s)
    ch0=cosine(s)
    A=up(sh*C*F/ch0)
    Mc=up((h*tan_up(s))**2/((1-dt)*ch0**2*(r-es)**2))
    assert Mc<kz and r-e0/rho-2*es>0 and sh/(2*rho**2*(r-e0/rho-2*es)**2)<1
    assert dt>2*A/q and th>s
    la=up(1/(1-sqrt(v)-g*g))
    assert 0<la<2 and sh*la/2<1 and (s**4/4+s**2)*h**2<10
    S=sh*(C*(2*ct+cb*F)+la)
    rn=(dt-2*A/q)*4*rho*rho*h*sine((th-s)/2)**2-pi**2-Mc*(Z-1)-20*A/q
    rl=k-pi**2-20*A/q-kp*(lam//2)*G*V*(Q(L,n*k))**2/ch0-2*V*h*sh/ch0*C*F
    if details:return [S,rn,rl,p,p2,ct,near,far,many,ce,cm,F,C]
    assert S<1 and rn>0 and (full or rl>0),(h,mode,float(S),float(rn),float(rl))
    return [(v*10**6)//1 for v in (1-S,rn,rl)]


import subprocess,math,hashlib
def run(cases,rows,exe,last=8,detail=0):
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
        if detail:print(T,len(lines),len(bad),bad[:1],flush=True)
        if not todo:break
        if len(todo)>50000 or (len(todo)>2500 and level>=6):break
    print(len(cases),paid,len(bad),len(set(tuple(t[:3]) for t in bad)),digest.hexdigest(),flush=True)
    return bad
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
    [100,50,930,1010,1090,2,70,65,10,8,41,0,0,11,28,62],
    [100,52,865,1020,1100,2,74,65,10,8,41,0,0,11,28,62],
    [100,55,810,1030,1120,2,77,65,11,8,41,0,0,11,28,62],
    [100,60,780,1040,1130,2,77,65,12,9,41,0,0,11,28,62],
    [100,65,760,1045,1150,2,76,65,13,9,41,0,0,11,28,62],
    [100,70,730,1050,1150,2,77,65,14,9,41,0,0,11,28,62],
    [100,75,710,1050,1160,2,76,65,14,9,41,0,0,11,28,62],
    [100,80,680,1060,1160,2,77,65,15,9,41,0,0,11,28,62],
    [100,85,650,1060,1160,2,78,65,15,9,41,0,0,11,28,62],
    [100,90,630,1065,1160,2,79,65,15,9,41,0,0,11,28,62],
    [100,94,600,1065,1160,2,80,80,17,11,41,0,0,11,28,62],
    [100,96,580,1070,1160,2,83,90,19,13,41,0,0,11,28,62],
    [100,98,565,1075,1160,2,80,90,19,13,41,0,0,11,40,74],
    [100,99,550,1075,1160,2,82,100,20,16,100,0,0,13,40,74],
    [100,100,540,1080,1160,2,84,100,21,16,100,0,0,20,41,74],
    [100,85,650,1060,1160,1,78,65,15,9,30,0,0,11,28,62],
    [100,90,630,1065,1160,1,79,80,17,11,41,0,0,11,28,62],
    [100,94,600,1065,1160,1,81,80,17,11,30,0,0,11,28,62],
    [100,96,580,1070,1160,1,79,90,19,13,30,0,0,11,40,74],
    [100,98,565,1075,1160,1,80,95,20,14,41,0,0,13,40,74],
    [100,99,550,1075,1160,1,82,90,19,13,30,0,0,20,41,74],
    [100,100,540,1080,1160,2,88,100,21,16,100,1,0,11,28,62],
    [100,100,540,1080,1160,1,84,100,21,16,100,1,0,11,40,74],
    [100,48,960,1006,1050,2,69,65,10,8,41,0,0,11,28,62],
    [100,80,725,1050,1210,2,72,65,14,10,41,0,0,11,28,62],
    [100,85,700,1050,1220,2,72,65,14,10,41,0,0,11,28,62],
    [100,90,680,1060,1250,2,72,65,16,11,41,0,0,11,28,62],
    [100,93,670,1060,1230,2,72,65,16,10,41,0,0,11,28,62],
    [100,96,660,1060,1220,2,72,65,16,10,41,0,0,11,28,62],
    [100,100,645,1070,1230,2,73,65,17,10,41,0,0,11,28,62],
    [100,100,680,1050,1300,2,68,65,15,15,55,0,0,11,28,62],
    [100,90,680,1070,1190,2,73,65,16,9,41,0,0,11,28,62],
    [100,95,600,1080,1200,2,81,85,20,14,41,0,0,11,28,62],
    [100,99,550,1080,1150,2,83,100,21,15,41,0,0,13,40,74],
    [100,100,530,1080,1150,2,85,100,21,15,41,1,0,11,40,74],
    [100,50,900,1008,1080,2,72,65,10,8,41,0,0,11,28,62],
    [100,45,940,1006,1070,2,73,65,10,8,41,0,0,11,28,62],
    [100,50,860,1010,1100,2,75,65,10,8,41,0,0,11,28,62],
    [100,90,700,1070,1230,2,71,65,17,10,41,0,0,11,28,62],
    [100,98,675,1075,1240,2,71,65,18,11,41,0,0,11,28,62],
    [100,100,650,1075,1260,2,73,65,18,11,41,0,0,11,28,62],
    [100,100,625,1080,1270,2,76,65,19,12,41,0,0,11,28,62],
    [100,100,685,1080,1300,2,69,60,18,12,41,1,0,11,28,62],
    [100,100,570,1100,1170,2,85,90,22,14,41,1,0,11,28,62],
    [100,100,545,1090,1160,2,88,100,22,16,100,1,0,11,28,62],
    [100,99,540,1070,1150,1,83,100,20,15,55,0,0,20,41,74],
    [100,99,540,1070,1150,2,83,100,20,15,55,0,0,13,40,74],
    [100,51,790,1010,1080,2,80,65,10,8,41,0,0,11,28,62],
    [100,52,770,1010,1080,2,82,65,10,8,41,0,0,11,28,62],
    [100,95,680,1070,1250,2,71,65,17,11,41,0,0,11,28,62],
    [100,95,700,1080,1250,2,70,65,18,11,41,0,0,11,28,62],
    [100,99,555,1080,1160,2,82,100,21,16,100,0,0,13,40,74],
    [100,100,540,1090,1160,2,85,100,22,16,100,1,0,11,40,74],
    [100,100,620,1095,1250,2,74,65,20,11,41,0,0,13,40,74],
    [100,100,625,1090,1260,2,73,65,20,11,41,0,0,11,40,74],
    [100,100,630,1090,1240,2,76,70,20,12,41,0,0,11,28,62],
    [100,100,625,1100,1240,2,74,70,21,12,41,0,0,11,40,74],
    [100,100,620,1093,1265,2,78,65,20,12,41,1,0,11,28,62],
    [100,100,610,1094,1265,2,79,65,20,12,41,1,0,11,28,62],
    [100,101,535,1070,1140,2,83,100,19,14,41,0,0,13,40,74],
    [100,98,535,1065,1140,2,83,100,19,14,41,0,0,13,40,74],
    [100,99,530,1065,1140,2,84,100,19,14,41,0,0,13,40,74],
    [100,50,945,1002,1050,3,68,65,10,8,41,0,0,10,28,62],
    [100,51,850,1005,1050,3,75,65,10,8,41,0,0,10,28,62],
    [100,51,890,1003,1050,3,71,65,10,8,41,0,0,10,28,62],
    [100,52,865,1020,1100,3,74,65,10,8,41,0,0,10,28,62],
    [100,55,810,1030,1120,3,77,65,11,8,41,0,0,10,28,62],
]
def check(lo,hi):
    print("range",lo,hi,flush=True)
    for row in rows:
        assert row[0]==lo and row[11] in (0,1) and row[12]==0
    margins=[test(*r) for r in rows]
    print("guards",len(rows),min(x[0] for x in margins),min(x[1] for x in margins),min(x[2] for r,x in zip(rows,margins) if not r[11]),flush=True)
    with tempfile.TemporaryDirectory() as tmp:
        exe=str(Path(tmp)/'proof')
        src=Path(__file__).with_suffix('.cpp')
        for f in [src,Path(__file__)]:print(f.name,hashlib.sha256(f.read_bytes()).hexdigest(),flush=True)
        subprocess.run(['g++','-std=c++17','-Wall','-O2','-fsanitize=undefined','-fno-sanitize-recover=all',str(src),'-o',exe],check=True)
        count=sum(len(chambers(n,n,16)) for n in range(lo,hi+1))
        print("upper incidences",count,flush=True)
        assert not run(chambers(lo,hi,16),rows,exe,last=12)
        for i in range(lo,hi+1,5):
            work=chambers(i,min(hi,i+4),2,16)
            assert len(work)==71*min(5,hi+1-i)
            print("lower from",i,flush=True)
            b=run(work,rows,exe,last=12)
            if b:short(b)
            assert not b
    print("complete",lo,hi,flush=True)
if __name__=='__main__':check(100,149)
