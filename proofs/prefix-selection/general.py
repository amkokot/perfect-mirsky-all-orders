import sys
from pathlib import Path
from fractions import Fraction as F
import hashlib
import mpmath
assert mpmath.__version__=='1.3.0'
def physical(west):
    root=Path(__file__).resolve().parents[1]
    if not (root/'uniform-order-degree-reductions').is_dir():
        root=Path('notes')
    data=(root/'nested-cuts-and-binary-switch-faces/midblock/prefix_pinned.py').read_bytes()
    adapter=(root/'uniform-order-degree-reductions/certify.py').read_bytes()
    assert hashlib.sha256(data).hexdigest()=='b1d4dd67b8d37e3653b1ec69bf6e1de92435ba01b595fe71084d12b310b6b6c9'
    assert hashlib.sha256(adapter).hexdigest()=='60719685197470e9554dfb48883acfb38ddeb52e036c81cb102246b0acc75014'
    source=data.decode('ascii')
    part=adapter.decode().replace('\r','')
    local={'source':source}
    exec(part[part.index('def replace_once'):part.index('def prefix_checker')]+
         'if True:\n'+part[part.index('    changes = ['):part.index('    namespace =')],local)
    source=local['source']
    for old,new in (('max(f("12.5"),near','max(f("8"),near'),
                    ('leakage="13"):', 'leakage="13", vm, zm):'),
                    ('V=1/(rho**2+lam*(H**2-rho**2))','V=R(vm)'),
                    ('Z=1+(rho-1/rho)**2*lam*(1-lam)+(H-1/H)**2/4','Z=R(zm)'),
                    ('zz=f(".315")*nmin if Q(pop)==Q(".89") else f("3.8")*nmin**2/80','zz=f(".315")*nmin' if west else 'zz=f("3.8")*nmin**2/80'),
                    ('p=min(f(".15")','p=min(f(".05")'),
                    ('D=min((h*sin','Dterms=((h*sin'),
                    ('    j=(1-rho)','    D=min(q.a for q in Dterms)\n    j=(1-rho)'),
                    ('assert (p2*x+p1)*x+p0>0,"P5"', 'assert (1+y)*(Z-t/V)<chi or (p2*x+p1)*x+p0>0,"P5"'),
                    ('x=min(max(-p1/(2*p2),f(0)),V-1)','xv=-p1/(2*p2)\n    x=f([min(max(xv.a,0),(V-1).a),min(max(xv.b,0),(V-1).b)])')):
        assert source.count(old)==1
        source=source.replace(old,new)
    # Replaced by improved_bad() for all m
    source=source[:source.index('    for low,high in')]+source[source.index('    V=R(vm)'):]
    source=source.replace('f(".9999")','f(".9998")').replace('f(".0001")','f(".0002")')
    source=source.replace('f("5.1")','f("3.1")').replace('ch/Z>f(".5")','ch/Z>f(".625")')
    env={'__name__':'physical'}
    exec(compile(source,'physical','exec'),env)
    return env['prove']
def improved_bad():
    # Bound D / mean on a grid in the minimum physical radius.
    from math import isqrt
    lam=F('.56'); H=F('.96')
    peak=F(0)
    for j in range(530,1000):
        a,b=F(j,1000),F(j+1,1000)
        lb=F(isqrt(j*10**9),10**6)
        mean=a+lam*max(0,H-a)
        x=min(F('.085')/4,(1-lb)**2/mean)
        loss=1+lam*H*max(0,H/b-1)
        peak=max(peak,F('9.89')*x/((11+60*x)*loss-F('9.87')))
    assert peak<F('.05')
    # Nonleaking bad draw. aa <= .037, theta-aa>= .77
    assert F('9.89')*F('.085')/4/(240*(F('.53')*(F('.77')**2/2-F('.77')**4/24)-F('9.87')/240))<F('.05')
    return peak

operators=[physical(False),physical(True)]


import subprocess,json,time,os
from math import gcd
here=Path(__file__).resolve().parent
banks=[[120,810,1030,1100,81],[130,730,1050,1120,81],[140,680,1060,1130,81],[145,640,1060,1130,81],[150,610,1060,1130,81],[155,590,1060,1130,83],[157,580,1060,1130,83],[158,570,1055,1120,85],[168,560,1060,1130,85]]
targets={n:[(d,e) for d in range(2,16) for e in range(n-d+1,n+1) if gcd(d,e)==1] for n in range(160,255)}
def bankcheck(n):
    assert 160<=n<=254
    answers=[]
    for west,prove in enumerate(operators):
      for h,r,z,v,th in banks:
        if h>n:continue
        assert h*r>=86000 and th>=81 and r>=530 and z<=1085
        a=prove(n,n,F(h,n),1,F(r,1000),F(th,100),'.333','.044','.22',11,15,pop='.75' if west else '.56',height='.96' if west else '.97',energy='7.7' if west else '5.8',leakage=4 if west else 13,vm=F(v,1000),zm=F(z,1000))
        assert a and min(a)>0
        answers.append(a)
    return answers
def run(binary,n,d,e,depth):
    assert d<e<=n<d+e and gcd(d,e)==1
    active=[(i,i+1,8) for i in range(8)]
    paid=[]; pending=[]
    while active:
        params=[]
        for i,j,T in active:
            bins,step=(1,1000) if T<=256 else ((2,500) if T<=2048 else (4,250))
            if d>=7:step=5000
            params.append((n,d,e,i,j,T,bins,step,0))
        out=subprocess.run([binary],text=True,input=''.join(' '.join(map(str,v))+'\n' for v in params),stdout=subprocess.PIPE,check=True)
        lines=out.stdout.splitlines()
        assert len(lines)==len(params)
        active=[]
        for a,b in zip(params,lines):
            rr=tuple(map(int,b.split()))
            assert len(rr)==15 and rr[:6]==a[:6] and rr[6] in (0,1)
            i,j,T=a[3:6]
            c=(i,j,T,*a[6:8],*rr[7:])
            if rr[6]:paid.append(c)
            elif T>=2**depth:pending.append(c)
            else:active.extend([(2*i,2*i+1,2*T),(2*i+1,2*j,2*T)])
        if len(active)>96:raise ValueError(('too many splits',d,e,len(active)))
    ordered=sorted(paid+pending,key=lambda t:F(t[0],t[2]))
    pos=F(0)
    for i,j,T,*_ in ordered:
        assert F(i,T)==pos and i<j
        pos=F(j,T)
    assert pos==1
    return dict(n=n,d=d,e=e,paid=len(paid),digest=hashlib.sha256(json.dumps(paid).encode()).hexdigest(),pending=pending)
def main():
    binary=sys.argv[1]
    depth=int(sys.argv[2])
    assert __debug__
    print('Bad draw cap',improved_bad())
    assert len(sys.argv)>3
    report={}
    for n in map(int,sys.argv[3:]):
        report[n]={'banks':bankcheck(n),'chambers':[]}
        assert len(targets[n])==71
        for d,e in targets[n]:
            start=time.monotonic()
            result=run(binary,n,d,e,depth)
            report[n]['chambers'].append(result)
            if result['pending']: print(n,d,e,'pass',result['paid'],'open',len(result['pending']),str(result['pending'][:1]),round(time.monotonic()-start,3),flush=True)
        print(n,len(report[n]['chambers']),sum(c['paid'] for c in report[n]['chambers']),sum(len(c['pending']) for c in report[n]['chambers']),flush=True)
    if os.getenv('PM_RECORD'):
        with Path(os.environ['PM_RECORD']).open('x') as out:
            json.dump(dict(inputs={f:hashlib.sha256((here/f).read_bytes()).hexdigest() for f in ('general.cpp','general.py')},report=report),out,separators=(',',':'))
    assert all(not c['pending'] for item in report.values() for c in item['chambers'])
if __name__=='__main__':main()
