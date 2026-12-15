"""Verify the paired matching price from 18 and the hand estimates from 32."""
from fractions import Fraction as Q
import hashlib
from math import gcd,isqrt
from pathlib import Path
import subprocess
import tempfile

assert __debug__
ROOT=Path(__file__).resolve().parent
PI=Q(22,7)


def hand():
    for d,minimum,h0,tau0 in ((2,31,693,155),(3,28,745,232),(6,24,805,272),
                               (10,20,808,332),(14,17,786,397)):
        h0,tau0=Q(h0,1000),Q(tau0,1000)
        s=PI/minimum
        delta=2*s
        tangent=(s-s**3/6+s**5/120)/(1-s*s/2)
        u=(2*PI/d+2*delta)*tangent
        # The fifth degree lower sum keeps the small slack in the last row.
        assert (1-u+u**2/2-u**3/6+u**4/24-u**5/120)*(1-s*s/2)>h0
        tau=tangent+(1+tangent**2)*tangent/2 if d==2 else (tangent/(1-tangent*delta)+delta/2)/(1-delta**2/6)
        assert tau<tau0
        rad=(1-h0**2)*10**12
        z=Q(isqrt(rad.numerator//rad.denominator)+1,10**6)
        assert z*z>=1-h0*h0
        divisor=1+tau0**2/2-tau0**4/8
        assert divisor**2<=1+tau0**2
        assert h0*h0*(1-(z+h0*tau0)/divisor)/2 > PI**2/256


def main():
    hand()
    source=(ROOT/'convex1454.cpp').read_text()
    for anchor,file in [('    auto cosine_upper','orbit1461-support.inc'),
                        ('    const int bins=24;','orbit1461-pairs.inc')]:
        assert source.count(anchor)==1
        source=source.replace(anchor,(ROOT/file).read_text()+anchor)
    assert hashlib.sha256(source.encode()).hexdigest()=='2f8db84c572869b35fd145dabf155dae3836cd1bde7f9610034ffd4355efaba2'
    cases=[(n,d,e) for n in range(7,40) for d in range(2,n)
           for e in range(max(d+1,n+1-d),n+1) if gcd(d,e)==1]
    with tempfile.TemporaryDirectory() as tmp:
        exe=Path(tmp)/'proof'
        subprocess.run(['g++','-std=c++17','-O3','-UNDEBUG','-fsanitize=undefined',
                        '-fno-sanitize-recover=all','-x','c++','-','-o',exe],input=source,text=True,check=True)
        data=subprocess.check_output([exe],input=''.join('%d %d %d\n'%c for c in cases),text=True)
    rows=[tuple(map(int,l.split())) for l in data.splitlines()]
    assert len(rows)==len(cases)==3194 and [r[:3]for r in rows]==cases
    assert all(r[3] in (0,1) for r in rows) and sum(r[3] for r in rows)==3108
    assert max(r[0]for r in rows if not r[3])==17
    assert [r[:3]for r in rows if r[0]==17 and not r[3]]==[(17,2,17)]
    print('All perimeter sectors from 18; 3108/3194 at 7–39; all-order hand bounds from 32.')


if __name__=='__main__':
    main()
