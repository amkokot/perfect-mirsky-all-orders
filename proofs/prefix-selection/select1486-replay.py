"""Rational verification from the two denominators and maximal order. No row tables."""
import argparse
from math import ceil
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
import os
import subprocess
import tempfile

assert __debug__
ROOT=Path(__file__).resolve().parent


def module(name):
    from importlib.util import module_from_spec,spec_from_file_location
    spec=spec_from_file_location(name,ROOT/(name+'.py'))
    out=module_from_spec(spec)
    spec.loader.exec_module(out)
    return out


chord=module('one1459-replay')
ledger=module('small1421')
checks=module('upper1445-replay')
standard=module('guard1421')

EDITS = [
    ('''    if(n>=28){
''','''    if(n>=7){
'''),
    ('''              else if(balance_ok && h>=28 && nu>=100*m && (h==n || h==goal || h==ref)){
''','''              else if(balance_ok && h>=27 && nu>=100*m && (h==n || h==goal || h==ref)){
'''),
    ('''            for(I s=3*F/h;s<=12*F/h && s<1400*m;s+=F/h/2){
''','''            for(I s=3*F/h;s<=12*F/h && s<1400*m;s+=F/h/(d>=10?8:2)){
'''),
    ('''                I wt=pospart(center-ov);
''','''                I wt=pospart(center-ov);
                I u=wt/h;
                wt+=h*lo(lo(u,u),u)/3;
'''),
    ('''                I a=ratio(F,F-divq(sq(s),2,true))-F;
''','''                if(d>1 && D<F){
                    I cost=divq(sq(D),2,true)-lo(lo(D,D),lo(D,D))/24+divq(up(sq(sq(D)),sq(D)),720,true);
                    I value=pospart(lo(sn,wt)-h*cost);

                    I lower=F-d*E+lo(lo(E,E),F-(d-2)*E)*(d*(d-1)/2);
                    I norm=F-(d-1)*E/2+divq((d-1)*(d-2)*sq(E),6,true);
                    B=max(B,divq(W(lower)*value,d*norm));
                }
                I a=ratio(F,F-divq(sq(s),2,true)+lo(lo(s,s),lo(s,s))/24-divq(up(sq(sq(s)),sq(s)),720,true))-F;
'''),
    ('''                stops.emplace_back(B,a);
''','''                stops.emplace_back(B,a);
                if(h==ref && low>F-H){
                    I tax=ratio(up(a,F-low),low);
                    if(tax<F && B<=h*E)debitref=min(debitref,ratio(h*E-B,F-tax));
                }
'''),
    ('''                for(I mult:{1050*m,1100*m,1200*m,1400*m,1700*m,2*F,3*F,5*F}){
''','''                for(I mult:{1050*m,1100*m,1200*m,1300*m,1400*m,1500*m,1700*m,2*F,3*F,5*F}){
'''),
    ('''                    I need=lo(2*lo(PL,PL),pospart(sigma/4-sq(F/2-FMIN)));
''','''                    I need=lo(2*lo(PL,PL),pospart(sigma/4-up(F-E,sq(F/2-FMIN))));
'''),
    ('''                    I Lc=0,Qc=0,upper=0;
''','''                    I Lc=0,Qc=0,upper=0;
                   I cube=0;
                   for(int j=0;j<goal;j++){
                      I inv=ratio(F,lo(j<h?mult:F,prior[j]));
                      cube+=up(sq(inv),inv);
                   }
                   I correction=ratio(up(sq(ratio(PU,minQ)),ratio(cube,minQ)),12*(F-sq(beta)));
                   need=max(need,lo(2*lo(PL,PL),pospart((F-correction)/4-up(F-E,sq(F/2-FMIN)))));
'''),
    ('''               for(auto [b,a]:stops)if(b>energy)G=min(G,ratio(up(a,B),b-energy+up(a,B)));
''','''               I rate=F;
               for(auto [b,a]:stops)if(b>energy)rate=min(rate,ratio(up(a,B),b-energy+up(a,B)));
               G=min(G,rate);
'''),
    ('''               mx=max(mx,best[j]);I entry=min(H-z,mx);best[j]=entry+G;
''','''               mx=max(mx,best[j]);I entry=min(H-z,mx);best[j]=min(entry+G,entry+up(H-entry,rate));
'''),
]

DIGESTS = {
    1477: ['0ba7f50cb8dee1ca2cc34951e5bfb8a623e59d4b5e962d3287cf4892ebfa79e8', 'debcf89c70f582a8c449a8975118a424b1a9ab342ef5d4807b0172bf3f92e0e2'],
    1480: ['93fd9893ca663d4ba52868d7a6fb8ec6c8546bfb83f7cb8f56449e2e7e6bf0af', 'dc0eae38ee2bcbcb77b01cc93a2e6da47324ed92972c74986c37122aed509660'],
    1483: ['1c240f96acf92aff4e5f9e9dc28a470c3b31c6a814caef664248be4ba0398772', 'e5fdc8d36507ef85b18c4f9602c94b8ab2c2772423fbf2c23b4d94e2da45e859'],
    1484: ['b7ce86270d965a99530a44bbd643c6a05a034b8225be91afe6819c2a2bd6ed6e', '16a9914582c3f4fec3e27ee7abbc71692693d42f6ced52e9f7e215c6b8af3c7e'],
    1486: ['f01e2cc03589e49d9fc47a7eab861cc304623f24761ca3aaf9268b0df527f34c', 'a65c2eda11bd9cf8e8ffaccf87983f6d11dea9293b316d5f154bd964b53b3d4b'],
}


def sources(level):
    out=[]
    for src in chord.sources(1):
        for old,new in EDITS:
            if level==1477 and ('stops.emplace' in old or 'I wt=' in old or 'I a=ratio(F,F-divq(sq(s)' in old or 'for(I s=3*F' in old):
                continue
            assert src.count(old)==1
            src=src.replace(old,new)
        src=src.replace('if(h<28 || R<11','if(h<27 || R<11')
        if level>=1483:
            src=src.replace('vector<I>* fresh=nullptr) try','vector<I>* fresh=nullptr,I pivot=0,I roof=F) try')
            src=src.replace('Result res;res.start=start;',"""I H0=H;
    if(pivot>H){
       if(ref!=start || low<=F-H || width!=0)return Result();
       H=pivot;
    }
    Result res;res.start=start;""")
            src=src.replace('if(h>=start && lower>F-H','if(h>=start && lower>F-H0')
            src=src.replace('F-low','roof-low').replace('low>F-H){','low>F-H0){')
            src=src.replace('if(goal && h==goal){\n                prior=hist;',"""if(h==start && width==0 && h>=14 && disk>=910*m && H>=910*m){
                if(h==n)return 0;
                cap=min(cap,max(F-H,ratio(sq(PU),2*h*H)));
                excluded=true;
            }
            if(goal && h==goal){
                prior=hist;""")
            src=src.replace('if(depth==13 || u-l<=1)return false;',"""if(h==x.start && width==0 && l>F-x.H && depth>=5){
                                      bool yes=true;
                                      for(I t=x.H;t<F;t+=10*m){
                                          if(l<min(t+10*m,F) && !block(n,d,e,i,i+1,T,false,j,width,h,l,u,F,true,&caps,nullptr,t,min(t+10*m,F)).ok){yes=false;break;}
                                      }
                                      if(yes)return true;
                                   }
                                   if(depth==13 || u-l<=1)return false;""")
        if level>=1484:
            src=src.replace('I shifted=max(zz-1200*m,second);','I shifted=max(zz-1200*m,min(1000*F,second));')
        if level>=1486:
            src=src.replace('if(h==start && width==0 && h>=14 && disk>=910*m && H>=910*m){',"""if(h==start && disk>=710*m &&
               h*lo(4*lo(H,H),pospart(F-2*up(disk,root(W(F)*F-W(disk)*disk))))>=sq(PU)){""")
        out.append(src)
    assert [sha256(s.encode()).hexdigest() for s in out]==DIGESTS[level]
    return out


def audit(rows):
    checks.audit_boxes([row for row in rows if row[0]!=27 or row[6]==1000])
    for h,r,v,z,full,turn,sk,y in rows:
        if h!=27 or sk==1000:
            continue
        assert 110<=r<=390 and 1000<=v<=1330 and 1000<=z<=1165 and full in (0,1)
        assert 0<sk<1000 and 0<y<1000 and 0<turn<=500
        args=(h,Fraction(r,10),Fraction(v,1000),Fraction(z,1000),full)
        assert 140*args[1]<=6000
        angle(*args,Fraction(sk,1000),Fraction(turn,1000))
        assert standard.test(*args,Fraction(y,1000),Fraction(sk,1000)),(h,r,v,z)


# Same balance test with the lower endpoint 27. The separate check of
# 2 theta + 2 pi / h < 2.8 remains in standard.test.
Q,PI,dp=Fraction,standard.PI,standard.dp
def angle(h,R,V,Z,full,sk,nu):
    s=dp(PI/h)
    assert h>=27 and R>=11 and 0<sk<1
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


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    args=parser.add_mutually_exclusive_group()
    args.add_argument('--one',nargs=3,type=int)
    args.add_argument('--setup',action='store_true')
    args.add_argument('--coverage',action='store_true',help='Join previous ledgers with the listed targets, without verifying proofs.')
    args.add_argument('--shard',nargs=2,type=int)
    opts=parser.parse_args()
    for level in DIGESTS:
        sources(level)
    cases=sorted(routes)
    if opts.coverage:
        previous=set(ledger.expected())
        additions={row[:3] for f in ('gauge1439-pass.txt','upper1445-pass.txt') for row in checks.read_rows(f)}
        assert len(previous)==259 and len(additions)==46 and additions<=previous
        previous-=additions
        remaining=previous-set(cases)
        groups=ledger.roster(7)
        assert len(previous)-len(remaining)==55
        assert sum(w for n,d,e,w in groups if (n,d,e) in previous-remaining)==217
        assert {(d,e) for n,d,e in remaining if n==25}=={(13,14),(13,15)}
        assert max(n for n,d,e in remaining)==25
        print('Ledger only. Groups',len(groups)-len(remaining),'of',len(groups))
        ledger.audit(groups,remaining)
        return
    if opts.setup:
        print('Verified source hashes and roster for',len(cases),'groups')
        return
    if opts.one:
        case=tuple(opts.one)
        assert case in cases
        cases=[case]
    if opts.shard:
        index,count=opts.shard
        assert 0<=index<count<=len(cases)
        cases=cases[index::count]
    env=dict(os.environ)
    env.pop('PM_READ_CERT',None)
    with tempfile.TemporaryDirectory() as work:
        tmp=Path(work)
        binaries={}
        def build(level):
            proof,seek=tmp/f"proof{level}",tmp/f"seek{level}"
            for exe,src in zip((proof,seek),sources(level)):
                subprocess.run(['g++','-std=c++17','-O3','-UNDEBUG','-fsanitize=undefined',
                                '-fno-sanitize-recover=all','-x','c++','-','-o',exe],input=src,text=True,check=True)
            return proof,seek
        cert=tmp/'rows'
        tested=set()
        for case in cases:
            level=routes[case]
            if level not in binaries:
                binaries[level]=build(level)
            proof,seek=binaries[level]
            query='%d %d %d\n'%case
            proposals=subprocess.check_output([seek],input=query,text=True,env=env)
            rows=chord.reduce_rows(tuple(map(int,t[4:].split())) for t in proposals.splitlines() if t.startswith('ROW '))
            audit(set(rows)-tested)
            tested.update(rows)
            cert.write_text(''.join(' '.join(map(str,row))+'\n' for row in rows))
            result=subprocess.check_output([proof],input=query,text=True,env=dict(env,PM_READ_CERT=str(cert)))
            assert len(result.splitlines())==1 and result.startswith('TOTAL 1 1 '),(case,result)
            print(*case,level,len(rows),*result.split()[3:],flush=True)
    print('Certified groups:',len(cases))


# Routing is only a choice of proof attempts. No inequality or row is loaded.
routes={}
for case in [(27, 2, 27)]:
    assert case not in routes
    routes[case]=1477
for case in [
    (25, 3, 23), (25, 5, 21), (25, 7, 19), (25, 9, 17), (25, 11, 15),
    (26, 2, 25), (26, 3, 25), (26, 3, 26), (26, 4, 23), (26, 5, 22),
    (26, 7, 20), (26, 8, 19), (26, 9, 19), (26, 9, 20), (26, 9, 22),
    (26, 9, 23), (26, 10, 17), (26, 11, 16), (27, 3, 25), (27, 4, 25),
    (27, 4, 27), (27, 5, 23), (27, 7, 22), (27, 7, 23), (27, 7, 24),
    (27, 7, 25), (27, 7, 26), (27, 7, 27), (27, 9, 19), (27, 11, 17),
    (27, 13, 15), (27, 14, 17), (27, 14, 19), (27, 14, 23), (27, 14, 25),
    (27, 14, 27), (28, 2, 27), (28, 3, 26), (28, 4, 25), (28, 5, 24),
    (28, 6, 23), (28, 7, 22), (28, 8, 21), (28, 9, 20), (28, 10, 19),
    (28, 11, 18), (28, 12, 17), (28, 13, 16), (28, 14, 15),
]:
    assert case not in routes
    routes[case]=1480
for case in [(26, 13, 14), (27, 14, 15)]:
    assert case not in routes
    routes[case]=1483
for case in [(25, 2, 25)]:
    assert case not in routes
    routes[case]=1484
for case in [
    (23, 8, 17), (23, 12, 17), (23, 12, 19), (23, 12, 23), (24, 3, 22),
    (24, 5, 21), (24, 5, 22), (24, 5, 23), (24, 5, 24), (24, 6, 19),
    (24, 7, 18), (24, 8, 17), (24, 9, 16), (24, 11, 14), (25, 13, 16),
    (25, 13, 17), (25, 13, 18), (25, 13, 19), (25, 13, 20), (25, 13, 21),
    (25, 13, 22), (25, 13, 23), (25, 13, 24), (25, 13, 25), (26, 9, 25),
    (26, 9, 26),
]:
    assert case not in routes
    routes[case]=1486

all_groups={row[:3] for row in ledger.roster(7)}
assert set(routes)<=all_groups
assert {row for row in all_groups if 26<=row[0]<=28}<=set(routes)
assert {row for row in all_groups if row[0]>=29}==set(chord.roster())

if __name__=='__main__':
    main()
