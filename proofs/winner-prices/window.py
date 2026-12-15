"""Exact WINDOW and APEX estimates for ordinary PM. No native sector replay."""
import argparse
from math import ceil, floor, isqrt
from pathlib import Path
import sys

if not __debug__:
    raise SystemExit("Assertions required; omit -O and -OO.")

sys.path.insert(0, str(Path(__file__).resolve().parent))
import apex
import roots
from verify import PI, Q


S = 10**12
P = Q("9.87")
I = 2*P
C = Q(".9")
K2, K3 = Q("11.5"), Q("10.1")
ZMAX = Q("1.135")
ZERO = (Q(0),)*3


def down(v):
    return Q(floor(S*v), S)


def up(v):
    return Q(ceil(S*v), S)


def root(v):
    assert v > 0
    return Q(isqrt(v.numerator*S*S//v.denominator), S)


def constants():
    a, b = Q("3.14159"), Q("3.1416")
    assert a < PI-Q("2e-24") < PI+Q("2e-24") < b and b*b < P
    r = 1-Q(6, 194**2)
    assert 2*a*r*Q(177, 178)*(1-P/24) > Q("3.6")
    assert 4*r*r*Q(176, 178) > Q("3.8") > Q(30*24, 194)
    assert Q(".999")*Q(193**2-5, 194**2)/b > Q(".314")
    assert P < Q(".073")**2*31*116
    for z, base in ((Q(".314"), K2), (Q(30), K3)):
        u = Q("3.6")*(Q(1, 194)+Q("1.15")/20)
        F = u/(z*(z-Q("1.2")/194)-u/194)
        assert 0 < F/194 < Q(".1")
        assert Q("6.9")*(24/(194*Q("3.6")))**2+(Q(".56")+Q(2, 194))*F < base-10


def add(sums, width, f):
    assert 0 < f <= 1
    a, b, c = sums
    fee = up(max((1-C)**2, (f*f-C)**2/(f*f)))
    return a+width*f, b+width*f*f, c+width*fee


def charge(length, B, D, mass):
    """Maximum excess after the base price on at most length cuts."""
    if D == 0:
        return Q(0)
    p = D/(B+D)
    full = min(length, mass//p)
    if full == length:
        return length*D
    left = mass-full*p
    assert 0 <= left < p <= 1
    return up(full*D+B*left/(1-left))


class Band:
    def __init__(self, L, d):
        self.L, self.d = L, d
        m = 1-Q(d-1, L)
        c = 1-5/(L*m)**2
        self.g = 1/(m*m*c)
        self.X = I*self.g*Q(2*d-1, 4*d*d)
        self.T = (1-d*self.X/L**2)*(1-I/(3*(L*m)**2))
        self.r = (Q(3, 2)/m-Q(1, 2*d))/(self.T*c)
        self.start = 1/self.r
        self.H = down(1-(d-1)*self.X/L**2-max(P*self.r**2/(2*d*L), I/(L*m)**2))
        self.K = K2 if d == 2 else K3
        w = 1-(d-1)/(L*m)
        assert L >= 194 and L*m >= 178 and w > 0 and d*self.X <= 12
        assert self.T >= Q(".999") and Q(".6") < self.start < 1 and self.H > 0
        self.mult = self.X*d*d*(d-1)/(I*(1-I/(6*d*d))*L*w*w)
        self.stats = (0, L, 1, 1)

    def price(self, l, y, z, sums):
        assert self.start <= l <= y <= 1 and 0 < z <= 1
        L, d = self.L, self.d
        m, s, fee = (v/y for v in sums)
        Z = (1+fee/(2*C))**2
        rank = L*l*z*z
        assert rank >= 31 and 1/s <= Q("1.15") and Z <= ZMAX, (L, d, y, rank, 1/s, Z)
        count, low, high, prod = self.stats
        self.stats = count+1, min(low, rank), max(high, 1/s), max(prod, Z)

        K = self.K+22*(Z-1)
        cap = K/(l*(z+root(z*z-K/(L*l))))
        A = 4*P/(2*L*l*l-9*P/L)
        gain = self.T*(1-((self.r*y-1)/4+1-2*m+s)/m)
        assert 0 < gain <= 1 and A > 0
        gy = self.g*y
        b = max(0, gy*Q(3*d-1, 2*d)-gain)
        B = up(I/(2*d)*max(b, 2*(gy-gain)))
        tau = Q(".999")/(1+(Z-1)/4)
        if tau > gy:
            cap = min(cap, I*y*(self.g/tau)**2/4)
            if gain >= gy:
                cap = min(cap, A+max(0, I/(4*l)-A)*b/(b+tau-gy))
        cap, base = up(cap), up(A+B)
        t = self.mult*y/z
        mass = up(1+min(t, root(t)+Q(1, S)))
        return cap, (base, B, max(0, cap-base), mass)

    def discrete(self):
        n, d = self.L, self.d
        step = Q(1, n)
        k = ceil(n*self.start)
        f = self.H
        sums = add(ZERO, k*step, f)
        floors, cuts = [f], []
        for h in range(k, n+1):
            cap, prices = self.price(h*step, h*step, f, sums)
            if h == n:
                break
            cuts.append(prices)
            recent = cuts[-d:]
            j = len(recent)
            base, B, D, mass = zip(*recent, strict=True)
            cost = sum(base)+charge(j, max(B), max(D), mass[-1])
            f = down(min(f, max(f-step*cap, floors[-j]-step*cost)))
            floors.append(f)
            sums = add(sums, step, f)
        assert self.stats[0] == len(floors) == n-k+1

    def continuum(self):
        width = (1-self.start)/64
        f = self.H
        sums = add(ZERO, self.start, f)
        total = A = B = D = mass = Q(0)
        for i in range(64):
            l = self.start+i*width
            z = root(f*f-(self.K+22*(ZMAX-1))*width/l)
            _, prices = self.price(l, l+width, z, add(sums, width, z))
            # Keep the maxima separate: a window may straddle cells.
            A, B, D, mass = map(max, (A, B, D, mass), prices)
            cost = charge(self.d, B, D, mass)
            total += width*(A+cost/self.d)
            nxt = down(self.H-total-(A+cost)/self.L)
            assert 0 < nxt <= f
            f = nxt
            sums = add(sums, width, f)
        assert self.stats[0] == 64 and l+width == 1


def report(label, rows):
    counts, ranks, vs, zs = zip(*rows, strict=True)
    bounds = floor(1000*min(ranks)), ceil(1000*max(vs)), ceil(1000*max(zs))
    print(f"PASS {label}: {len(rows)} bands, {sum(counts)} checks;",
          f"rank >=, V <=, Z <= {bounds}/1000")


def upper(tail):
    constants()
    apex.tail(True)
    rows = []
    for d in range(2, 25):
        band = Band(320, d)
        band.continuum()
        rows.append(band.stats)
    assert len(rows) == 23
    report("N>=320 d=2..24", rows)
    if tail:
        return
    rows = []
    for n in range(194, 320):
        for d in range(2, 17):
            band = Band(n, d)
            band.discrete()
            rows.append(band.stats)
    assert len(rows) == 1890
    report("N=194..319 d=2..16", rows)
    for lo, hi, first, count in ((194, 320, 17, 20088), (320, 450, 25, 31056)):
        checked = 0
        for t in range(lo+1, hi+1):
            for key in roots.events(t):
                if key[1] >= first:
                    assert apex.trial(*key) == "apex", key
                    checked += 1
        assert checked == count
        print(f"PASS APEX N={lo}..{hi-1} d>={first}: {checked} groups")


def lower(emit):
    groups, through = roots.layer(40, 194)
    assert (len(groups), sum(groups.values()), len(through), sum(through.values())) == (
        12273, 226162, 5566, 140336)
    residual = [key for key in sorted(groups) if apex.trial(*key) != "apex"]
    assert len(residual) == 6435 and sum(groups[k] for k in residual) == 97041
    if emit:
        for key in residual:
            print(*key)
    else:
        print("PASS 40..193: 5838 APEX, 5566 transfers to 194; 6435 residual (not replayed)")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--tail", action="store_true", help="only the two uniform estimates")
    mode.add_argument("--emit", choices=("residual",), help="only list remaining native triples at 40..193")
    args = parser.parse_args()
    if not args.emit:
        upper(args.tail)
    if not args.tail:
        lower(args.emit)
