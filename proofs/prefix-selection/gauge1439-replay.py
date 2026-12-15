"""Reproduce the 26 passing groups with a short insertion in the common proof."""
import hashlib
import importlib.util
import subprocess
import sys
import tempfile
from pathlib import Path
from fractions import Fraction as Q
assert __debug__
ROOT=Path(__file__).resolve().parent

def source():
    s=(ROOT/'prefix1421.cpp').read_text()
    assert hashlib.sha256(s.encode()).hexdigest()=='9c082196198c830f7be420cd7b5ce89a06f8a65a780f8fcd82d73e256ab355dd'
    def add(anchor,value):
        nonlocal s
        assert s.count(anchor)==1
        s=s.replace(anchor,value+anchor)
    s='#include <array>\n#include <map>\n'+s
    add('struct Result',(ROOT/'vertex1426.inc').read_text()+(ROOT/'gauge1439.inc').read_text())
    add('    start+=shift;','    start=vertex_floor(n,d,e,p,ii,jj,den,E,start);\n')
    add('    I chord=',"""    auto [gaugeE,gaugeH]=gauge_slack(n,d,e,p,ii,jj,den,E);
    if(gaugeE<0){res.ok=true;res.last=n;return res;}
    auto gauge_debit=[&](int h,I lower,I old){
        if(lower>F-gaugeH)old=min(old,up(h*gaugeE,ratio(lower,lower-F+gaugeH)));
        return old;
    };
""")
    s=s.replace(' I debitref=ref*E;',' I debitref=gauge_debit(ref,low,ref*E);')
    add('            I z=hist.back()',(ROOT/'pin-simple.inc').read_text())
    add('            if(h==d && h<n && other<F)','            if(pinned<F){cap=min(cap,pinned);excluded=true;}\n')
    add('                 if(h<=39)for(const auto& row:extra)','                 if(h==16 && V<=1160*m && Z<=1032*m && R>=14350*m && w>=16*(1800*m+up(225*m,res.V)*h))return true;\n')
    add('            if(gap && lo(z,z)>gap)',"""            if(nu>0 && gaugeE<F){
                I x=min(F/2-nu,ratio(A,nu)), y=lo(sig,lo(nu+x,nu+x));
                if(y>A+sq(x)){
                    I prob=F-ratio(A+sq(x),y);
                    if(prob>0){I trial=F-gaugeH+ratio(h*gaugeE,prob);
                        if(trial<F){cap=min(cap,trial);excluded=true;}}
                }
            }
""")
    anchor='               if(prob>0)G=min(G,ratio(min(Rcap,flux),prob));'
    s=s.replace(anchor,anchor+'\n               if(prob>0 && gaugeE<F)G=min(G,F-gaugeH+ratio(h*gaugeE,prob));')
    s=s.replace('n>=32?16384:n>=30?1024:256','n>=27?8192:1024')
    assert hashlib.sha256(s.encode()).hexdigest()=='fa9dc06f6b76b140b7ca4eb024f852147a2b3578d62b6d3e20ac1315e7086ff2'
    return s

def main():
    spec=importlib.util.spec_from_file_location('pm_chord_guard',ROOT/'guard1421.py')
    guard=importlib.util.module_from_spec(spec);spec.loader.exec_module(guard)
    assert guard.test(16,Q('14.35'),Q('1.16'),Q('1.032'),0,Q('.096'))
    data=[list(map(int,l.split())) for l in (ROOT/'gauge1439-pass.txt').read_text().splitlines() if l and not l.startswith('#')]
    assert len(data)==len(set(tuple(x[:3]) for x in data))==26
    assert sum(n-max(7,e,(n//d)*d)+1 for n,d,e,*_ in data)==121
    with tempfile.TemporaryDirectory() as tmp:
        exe=Path(tmp)/'proof'
        subprocess.run(['g++','-std=c++17','-O3','-fsanitize=undefined','-fno-sanitize-recover=all','-x','c++','-','-o',exe],input=source(),text=True,check=True)
        for n,d,e,leaves,fine in data:
            if '--smoke' in sys.argv and (n,d,e)!=(31,16,19):continue
            out=subprocess.check_output([exe],input=f'{n} {d} {e}\n',text=True)
            assert out.splitlines()==[f'TOTAL 1 1 {leaves} {fine}'],(n,d,e,out)
            print('PASS',n,d,e,leaves,fine,flush=True)
if __name__=='__main__':main()
