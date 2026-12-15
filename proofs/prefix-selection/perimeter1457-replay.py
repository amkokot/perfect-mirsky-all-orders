"""Four all-order inequalities and an independent enumeration of the small sectors."""
from fractions import Fraction as Q
from math import gcd, isqrt
from pathlib import Path
import subprocess
import tempfile

assert __debug__
ROOT = Path(__file__).resolve().parent
PI = Q(22, 7)


def hand():
    for d, minimum, h0, tau0 in ((2,39,750,123),(3,34,790,190),(7,28,850,232),(14,21,840,314)):
        h0, tau0 = Q(h0,1000), Q(tau0,1000)
        s = PI/minimum
        delta = 2*s
        # The first five terms (through degree five for sine, four for cosine)
        # give directed bounds on tan(s). Use the simpler lower cosine.
        sin_up = s-s**3/6+s**5/120
        tangent = sin_up/(1-s*s/2)
        u = (2*PI/d+2*delta)*tangent
        assert (1-u+u**2/2-u**3/6)*(1-s*s/2) > h0
        if d == 2:
            slope = tangent+(1+tangent**2)*tangent/2
        else:
            assert tangent*delta < 1
            slope = (tangent/(1-tangent*delta)+delta/2)/(1-delta**2/6)
        assert slope < tau0
        # Upper bound sqrt(1-H0^2) on a rational grid.
        sq = (1-h0**2)*10**12
        z = Q(isqrt(sq.numerator//sq.denominator)+1,10**6)
        assert z*z >= 1-h0*h0
        assert h0*h0*(1-z-h0*tau0)/2 > Q(1,16)
    assert PI**2 < 10


def main():
    hand()
    cases = [(n,d,e) for n in range(7,40) for d in range(2,n)
             for e in range(max(d+1,n+1-d),n+1) if gcd(d,e)==1]
    with tempfile.TemporaryDirectory() as tmp:
        binary = Path(tmp)/'perimeter'
        subprocess.run(['g++','-std=c++17','-O3','-UNDEBUG','-fsanitize=undefined',
                        '-fno-sanitize-recover=all',ROOT/'convex1454.cpp','-o',binary],check=True)
        stdout = subprocess.check_output([binary],text=True,input=''.join('%d %d %d\n'%c for c in cases))
    rows = [tuple(map(int,line.split())) for line in stdout.splitlines()]
    assert len(rows)==len(cases)==3194 and [r[:3] for r in rows]==cases
    assert all(r[3] in (0,1) for r in rows) and sum(r[3] for r in rows)==3095
    assert max(r[0] for r in rows if not r[3])==18
    assert [(r[1],r[2]) for r in rows if r[0]==18 and not r[3]]==[(2,17)]
    assert sum(r[0]>=19 for r in rows)==2876
    print('Four hand bounds, 2876/2876 sectors at 19–39, 3095/3194 at 7–39.')


if __name__=='__main__':
    main()
