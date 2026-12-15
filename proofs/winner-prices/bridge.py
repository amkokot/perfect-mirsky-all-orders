"""BRIDGE with HALFTURN: one forward test per ordinary PM block. No native replay."""
import argparse
from collections import Counter
from hashlib import sha256
from math import ceil, floor, gcd, isqrt
from pathlib import Path
import sys
from typing import NamedTuple

if not __debug__:
    raise SystemExit("Assertions required; omit -O and -OO.")

sys.path.insert(0, str(Path(__file__).resolve().parent))
import apex
import roots
import window
from apex import up
from verify import PI, Q
from window import S


SS = S*S
P, J = window.P, window.I
P100, J100 = 987, 1974
CENTERS = (98*S//100, 90*S//100, 80*S//100)
GATE = 90
PI_UP = Q("3.1416")
assert 100*P == P100 and 100*J == J100 == 2*P100
assert Q("9.8696") < (PI-Q("2e-24"))**2 < (PI+Q("2e-24"))**2 < P
assert Q("3.14159") < PI-Q("2e-24") < PI+Q("2e-24") < PI_UP and S % 1000 == 0


def halfturn(h, R, V, Z, f, C=None):
    """Rational sufficient test of HALFTURN, including the absorption budget."""
    assert 1 <= V and 1 <= Z and 0 < R <= h and 0 < f <= Q(1, 11)
    if R < 17 or 3*V > 4 or Z > Q("1.165") or Q(".667")*R <= Q("10.2")+22*(Z-1):
        return False
    s, p = PI_UP/h, PI_UP/R
    c = 1-s*s/2
    v = p/(c*c)
    assert v < Q(1, 2)
    k = v*(1+v*s*s/(Q(1, 2)-v))
    if C is None:
        C = (1-f)/k
    assert k/c < Q(".2") and 2 < C and k*C <= 1-f

    B = s*s+(Z-1)*(3*s*s+p*p+2*s*p)
    e = Z-1+Q(".35")*B
    loss = Q(".04")+Q("3.24")*(Z-1)+Q("4.4")*B
    if 6*e > 1 or 3*V*(e+loss/(C-2)) > 1:
        return False

    def radial(t):
        return (1-V*t)/(4*(1-t)**2)-1/(4*(Z-t/V))

    A = max(0, min(radial(Q(0)), radial(Q(1, 3))))
    y = (loss-A)/(C-2)
    z = (Q("1.8")-V)**2/(V*(C-2))
    T = V*(e-A+y)/(1+V*z)
    if 4*T > 1:
        return False

    u = Q(".7")*s*s
    b = Q(1, 7)

    def mass(t):
        return V*(1+t/(Q(".95")-t))

    def surplus(t):
        return 2-t-u-mass(t)

    def inverse(t):
        return (1-t)**2+u*t

    if T >= b:
        for t in (b, T):
            if t*surplus(t) < max(0, y-z*t)*inverse(t):
                return False
    assert surplus(b) > 0 and y > 0
    ratio = inverse(b)/surplus(b)
    beta = max(Q("1.6"), ratio*mass(b))
    cost = max(Q("3.2"), ratio*(mass(b)+b/((1-b)*(1-s*s/6))**2))
    main = 1-(beta+C/(4*(1-s*s)))*y
    gap = 3*(1-b)*main-1
    return gap > 0 and (C-cost)*gap >= 3*beta**2*y


def axis(h, rank, V, Z, f, unit=1):
    """AXIS: the same rank line in rational units or in integer grid units."""
    return (h >= 45 and 0 < 30*f <= unit and 200*V <= 261*unit and 15*Z <= 17*unit
            and 50*(rank-24*unit) >= 128*max(0, 50*V-59*unit))


class Result(NamedTuple):
    reason: str
    first: int
    last: int
    radius: int
    margin: int
    rank: int
    V: int
    Z: int

    @property
    def closed(self):
        return self.reason in ("chord", "tilt")


def upper_root(num, den):
    assert num > 0 and den > 0
    return 1+isqrt((num-1)//den)


class Sector:
    """All irrational estimates are removed before the rank loop."""
    def __init__(self, n, d, e):
        M, D = n//d*d, d*e
        a = min(M, e)
        assert 40 <= n < 450 and 2 <= d < e <= n and gcd(d, e) == 1 and n+1 == a+d
        A, c = Q(D, M), 1-P/(2*a*a)
        x = (d-1)/(d-2+A)
        X = x*(A-x)/(D*D*c)
        E = J*X
        assert 0 < x < 1 and 2*x <= A and d*c*(1-d*E) > 1
        assert x*(A-x) == (1-x)*(d-1+x)
        self.m, self.l = x.numerator, x.denominator
        self.loss = ceil(S*X)
        delta = (max(x, 1-x)/D)**2
        self.bend = ceil(S*(X+delta/c))
        self.offset = floor(S*delta)

        forward = (x/e+(A-x)/(D*c*(1-d*E)))/(1-J/(3*e*e))
        T = forward
        if d >= 8:
            b = (e-d)*E
            assert b < 1
            T = min(T, (b*e/(Q("19.7392")*(1-b))+Q(1, d))/(1-J/(3*d*d)))
        assert 0 < P*T*T < Q(1, 4) and n*forward > 1
        k = ceil(1/(T*(1-Q("9.8696")*T*T/4)))
        self.k = max(k, d+1) if e == d+1 else k
        w = window.root(n*forward-1)+Q(1, S)
        height = min(max(n*P*T*T/(2*d), J/(e*e)),
                     max(J*forward/e, P*forward*(w/d+forward/2)))
        self.H = floor(S*(1-(d-1)*E-height))
        self.slope = ceil(S*T)
        self.gain = floor(S*(1-d*E)*(1-J/(3*e*e)))
        assert 12 <= self.k <= n and 0 < self.H <= S and 0 < self.gain <= S

        r = 1-E
        lower = 2*Q("3.14159")*r*(1-Q(1, e))*(1-P/(6*d*d))/d
        if d == 2:
            z = (1-2*E)*(1-J/(3*e*e))*Q("3.14159")*D*M*c/(e*J)
        else:
            z = 4*r*r*(1-Q(2, e))/(2*d*E)
        assert lower > 0 and z > 2
        self.chord = ceil(S*Q("7.3")*(2*E/lower)**2)
        self.overhead = ceil(S*Q("3.6")/(18*z*(z-Q("1.2"))))

        self.flow = ceil(S*X*D*D/max(Q(2, 5), 1-P/(3*d*d)))
        self.short = max(M, e)
        s = abs(M-e)
        self.span = s if 3*s < d and self.short-s >= self.k else 0
        if self.span:
            shift = (Q(1, s)+Q(1, e))/d
            self.shifted = ceil(S*(self.short*X+s*shift**2)*s*d*d/(4*(1-4*P/(3*d*d))))


def fee(square, center):
    return max((S-center)**2, up((square-center*S)**2, square))


def window_cost(start, bases, prices, extras, mass):
    cost = bases[-1]-bases[start]
    D = max(extras[start:])
    if not D:
        return cost
    # window.charge in grid units: take whole caps, then one fractional payment.
    B, length = max(prices[start:]), len(prices)-start
    full, left = divmod(mass*(B+D), S*D)
    if full >= length:
        return cost+length*D
    return cost+full*D+up(B*left, S*(B+D)-left)


def trial(n, d, e, *, axial=False):
    arc = Sector(n, d, e)
    k, H, X = arc.k, arc.H, arc.loss
    D, p = d*e, -pow(e, -1, d) % d
    den, pole = D*arc.l, e*arc.l
    floors, scales = [H], [S]
    bases, prices, extras = [0], [], []
    square = k*H*H
    fees = [k*fee(H*H, c) for c in CENTERS]
    saved = anchor = 0
    for h in range(k, n+1):
        i = h-k
        f, scale = floors[i], scales[i]
        V = up(h*SS*S, square)
        Z = up((S+min(up(v, 2*c*h) for v, c in zip(fees, CENTERS, strict=True)))**2, S)
        rho = f*S//scale
        rank = h*rho*rho//S
        if h*f < 5*S:
            return Result("slope", k, h, f, 0, rank, V, Z)
        a = 100*(h*f)**2-P100*SS
        eta = (6*a-P100*SS)*4*SS//(6*a*(3*S+Z))
        assert 0 < eta <= S

        # The only interior angle is m/l, the crossing of the polygon bounds.
        left = (h*p % d)*e
        right = left+h
        v = left*arc.l+h*arc.m
        assert 0 <= left < right <= D and 0 < v < den
        margin = v*(den-v)*S//(den*den)-up(h*h*(arc.bend*S-arc.offset*eta), eta)
        z = up((18*S+h*V)*arc.overhead, S)
        if axial:
            chord = axis(h, rank, V, Z, z, S)
        else:
            chord = 11*z <= S and rank >= 17*S and (
                h >= 40 and V <= 125*S//100 and Z <= 111*S//100 and rank >= 27*S or
                halfturn(h, Q(rank, S), Q(V, S), Q(Z, S), Q(z, S)))
        if h == n or (not chord and margin <= 0):
            reason = "chord" if chord else "tilt" if margin > 0 else "guards"
            return Result(reason, k, h, f, margin, rank, V, Z)

        A = up(4*P100*S, 200*h*h-9*P100)
        error = up((Z-S)*SS, (S+isqrt(square//h))**2)
        C = 0
        if error < S:
            tax = max(0, h*arc.slope-S)+4*error
            C = max(0, arc.gain-up(arc.gain*tax, 4*S-2*error))
        mid = max(0, h*X+up(arc.m*(h*arc.m*S-C*pole), d*pole*pole))
        end = max(0, up(h*S-C*e, d*e*e))
        B = up(J100*max(mid, end), 100)
        Y = up(J100*h*X, 100)
        cost = h*h*X*D*D
        winding = eta*min(left, D-right)**2
        cap = S
        if chord:
            if axial:
                K = 10*S+11*(Z-S)+h*h*arc.chord+up(2*h*z, 5)
                bend = 10
            else:
                K = 10*S+22*(Z-S)+h*h*arc.chord+up((50+14*h)*S*z, 25*(S-z))
                bend = 54
            assert bend*K < 100*rank
            root = isqrt(rho*rho-up(bend*S*K, 100*h))
            cap = min(cap, up(S*K, h*(rho+root)))
        if margin > 0:
            if winding >= cost:
                cap = min(cap, Y)
            else:
                w = right if 2*v <= den else D-left
                ratio = max(up(S*w, D), S-margin*den//min(v, den-v))
                cap = min(cap, max(Y, up(J100*ratio*ratio, 400*h*S)))
            delta = max(0, up(J100*S, 400*h)-A)
            mix = 0
            for b, m in ((mid, margin), (end, right*(D-right)*S//(D*D))):
                if b:
                    mix = max(mix, up(delta*h*b*S, h*b*S+eta*m))
            cap = min(cap, A+mix)

        # Charge the final block at its first mark, not at its unknown last mark.
        j = n-h
        landing = f-up(scale*cap, S)
        if j < d and landing > 0:
            mass = up(S*arc.flow*n*j, landing*(e-j)**2)
            if mass < S:
                cap = min(cap, A+up(S*B, S-mass))
        assert 0 < cap <= S
        bases.append(bases[-1]+min(cap, A+B))
        prices.append(B if cap > A+B else 0)
        extras.append(max(0, cap-A-B))
        best, start = f*S-scale*cap, i
        span = min(d-1, i)
        if span:
            t = up(S*arc.flow*h*span, f*(e-span)**2)
            mass = S+min(t, upper_root(t*S, 1))
            a = i-span
            charge = window_cost(a, bases, prices, extras, mass)
            proposal = floors[a]*S-scales[a]*charge
            if proposal > best:
                best, start = proposal, a
        if arc.span and h == arc.short:
            t = up(S*arc.shifted, f)
            a = i-arc.span
            charge = window_cost(a, bases, prices, extras, S+min(t, upper_root(t*S, 1)))
            proposal = floors[a]*S-scales[a]*charge
            if proposal > best:
                best, start = proposal, a

        # The adjacent-break tangent can restart or extend its current interval.
        half = up(Y, 2)
        step = half+up(cap*max(0, 2*cost-winding), max(cost, winding))
        saved -= scales[anchor]*step
        if f*S-scale*step > saved:
            saved, anchor = f*S-scale*step, i
        proposal = saved-scales[anchor]*half
        if proposal > best:
            best, start = proposal, anchor
        nxt = min(f, best//S)
        if nxt <= 0:
            return Result("floor", k, h, f, margin, rank, V, Z)
        total = (k+start)*scales[start]**2*H*H+SS*((i-start)*floors[start]**2+nxt*nxt)
        top = upper_root(total, (h+1)*H*H)
        assert nxt <= top <= S
        scales.append(top)
        floors.append(nxt)
        square += nxt*nxt
        for idx, c in enumerate(CENTERS):
            fees[idx] += fee(nxt*nxt, c)
    raise AssertionError((n, d, e))


def uniform():
    window.constants()
    apex.tail(True)
    # Use the same leakage payment in both infinite estimates.
    assert Q("1.25")/18 < Q("1.4")/20
    extra = Q("7.3")*Q(".132")**2+Q(".61")*Q(".35")*Q(".176")**2
    assert 10+22*Q(".105")+extra < Q("12.5")
    for z, base in ((Q(".314"), window.K2), (Q(30), window.K3)):
        u = Q("3.6")*(Q(1, 450)+Q("1.15")/18)
        F = u/(z*(z-Q("1.2")/450)-u/450)
        assert 0 < F/450 <= Q(".1")
        assert Q("7.3")*(24/(450*Q("3.6")))**2+(Q(".56")+Q(2, 450))*F < base-10
    rows = []
    for d in range(2, 25):
        band = window.Band(450, d)
        band.continuum()
        count, rank, V, Z = band.stats
        assert count == 64 and rank >= 40 and V <= Q("1.15") and Z <= Q("1.11")
        rows.append(band.stats)
    window.report("N>=450 d=2..24", rows)


def lower(emit):
    groups, through = roots.layer(40, GATE)
    assert (len(groups), sum(groups.values()), len(through), sum(through.values())) == (
        2180, 19897, 1151, 13758)
    counts, weights = Counter(), Counter()
    rem = []
    ranks = 0
    for key in sorted(groups):
        r = trial(*key)
        ranks += r.last-r.first+1
        counts[r.reason] += 1
        weights[r.reason] += groups[key]
        if not r.closed:
            rem.append(key)
    assert counts == {"chord": 637, "tilt": 762, "guards": 779, "slope": 2}
    assert weights == {"chord": 4987, "tilt": 10796, "guards": 4086, "slope": 28}
    digest = sha256("".join("%d %d %d\n" % key for key in rem).encode("ascii")).hexdigest()
    assert digest == "3dfd4194c5b9be21423cfde38449a1b3e3fb62301246a0cc250fcfbd96d4db9f"
    if emit:
        for key in rem:
            print(*key)
    else:
        print(f"PASS N=40..89: 1399 of 2180 groups, 15783 of 19897 incidences; {ranks} ranks;",
              "1151 transfers to 90")
        print("781 native groups (not replayed), last obstruction in units 1/%d:" % S,
              rem[-1], trial(*rem[-1]), flush=True)


def finite():
    for lo, hi, expected in ((GATE, 194, 10093), (194, 320, 22336), (320, 450, 34654)):
        counts = Counter()
        ranks = 0
        for t in range(lo+1, hi+1):
            for key in roots.events(t):
                result = trial(*key)
                assert result.closed and result.last == t-1, (key, result)
                counts[result.reason] += 1
                ranks += result.last-result.first+1
        assert sum(counts.values()) == expected
        print(f"PASS N={lo}..{hi-1}: {sum(counts.values())} groups, {ranks} ranks", counts, flush=True)


if __name__ == "__main__":
    assert halfturn(40, 27, Q("1.25"), Q("1.11"), Q(1, 11), Q("7.6"))
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--tail", action="store_true", help="just the two uniform estimates")
    mode.add_argument("--emit", choices=("residual",), help="only the remaining native triples from 40")
    args = parser.parse_args()
    if not args.emit:
        uniform()
    if not args.tail:
        lower(args.emit)
        if not args.emit:
            finite()
