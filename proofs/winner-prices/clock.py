"""Ordinary PM from terminal order 90: FLOW, AXIS and CLOCK. No input files."""
import argparse
from collections import Counter
from fractions import Fraction as Q
from math import ceil, floor, gcd, isqrt
import sys

if not __debug__:
    raise SystemExit("Assertions required; omit -O and -OO.")

GATE, START, CELLS = 90, 192, 112
MIN_PRODUCT = 37
S = 10**12
P, J = Q("9.87"), Q("19.74")
CENTERS = (Q(".98"), Q(".90"), Q(".80"))
GRID = tuple(int(S*c) for c in CENTERS)


def down(x):
    return Q(floor(x*S), S)


def up(x):
    return -down(-x)


def root(x):
    assert x > 0
    return Q(isqrt(floor(x*S*S)), S)


def div(a, b):
    assert b > 0
    return -(-a//b)


def fill(length, B, excess, mass):
    """Convex allocation in grid units, including a possible last partial cap."""
    if not excess:
        return 0
    k, rem = divmod(mass*(B+excess), S*excess)
    if k >= length:
        return length*excess
    return k*excess+div(B*rem, S*(B+excess)-rem)


def axis(h, mass, V, Z, f, unit=1):
    return (h >= 45 and 0 < 30*f <= unit and 200*V <= 261*unit and 15*Z <= 17*unit
            and 50*(mass-24*unit) >= 128*max(0, 50*V-59*unit))


def endpoints():
    """Hand inequalities in AXIS, sections 2-3. No search over pairs."""
    s, p = Q(".07"), Q(".131")
    for j, err in ((1, Q(".35")), (Q("1.8"), 4)):
        x = (2*j*p)**2
        assert x < Q(1, 4) and 4*j**4*(Q(1, 12)+x/(40*(1-x))) < err
    B = s*s+Q(2, 15)*(3*s*s+p*p+2*s*p)
    assert Q(2, 15)+Q(".35")*B-Q(1, 34) < Q(".108")
    assert Q(".04")+Q("3.24")*Q(2, 15)+4*B-Q("3.3")*s*s-Q(1, 34) < Q(".475")
    for x in (0, 1):
        U, C, T = Q("1.18")+Q(x, 8), Q(3, 10)*(24+16*x), Q(11-x, 50)
        assert T*(C-2+(Q("1.8")-U)**2) > U*(Q(".108")*(C-2)+Q(".475"))
        for t in (T, Q(1, 7)):
            H = 19*U/(19-20*t)
            N, I = 2-t-Q(".004")-H, (1-t)**2+Q(".004")*t
            assert (C-2)*t*N > (Q(".475")-Q(".18")*t)*I
            if t == Q(1, 7):
                assert C*N > 3*I*H


def constants():
    def atan(q, n):
        return sum(Q((-1)**i, (2*i+1)*q**(2*i+1)) for i in range(n))

    assert Q("3.14159") < 16*atan(5, 6)-4*atan(239, 3)
    assert 16*atan(5, 7)-4*atan(239, 2) < Q("3.1416") and Q("3.1416")**2 < P
    assert 100*P == 987 and 100*J == 1974 and 800*P < 6*(MIN_PRODUCT**2-P)
    endpoints()
    for d, a, s, W, overhead in ((2, 191, Q("1.011"), Q(".376"), Q("1.2")),
                                  (3, 96, Q(2), Q(".501"), Q(".1"))):
        E = J*W/(d*a*a)
        assert 2*Q("3.14159")*(1-E)*(1-Q(1, a))*(1-P/(6*d*d)) > Q("3.6")
        if d == 2:
            assert (1-2*E)*(1-J/(3*a*a))*(1-Q(5, a*a))*2*Q("3.14159")/J > Q(".314")
            z = Q(".314")*a
        else:
            assert 4*(1-E)**2*(1-Q(2, a)) > Q("3.8") > Q(".19")*2*J*W
            z = Q(".19")*a*a
        f = Q("3.6")*(1+Q("1.305")*s*a/18)/(z*(z-Q("1.2")))
        assert 0 < f < Q(1, 30)
        assert Q("7.3")*(2*s*J*W/(Q("3.6")*a))**2+Q(".4")*s*a*f < overhead


def occupancy(A, period, gap, width):
    """CLOCK (3): normalized count in a left-open interval of i cells."""
    weights = [0]
    for i in range(1, CELLS+1):
        x = i*width
        k = ceil(A*x/period)
        bound = max(k/A, (k+1)*x/(k*period))
        if gap:
            bound = min(bound, ceil(x/gap)/A)
        weights.append(ceil(S*bound))
    return weights


class Packets:
    """One bound for D <= d <= last; None means no upper limit."""

    def __init__(self, D, last):
        assert 2 <= D and (last is None or D <= last)
        self.D = D
        self.A = Q(8*D if last is None else max(START+1-last, 8*D))
        self.U = Q(1, 8) if last is None else min(Q(1, 8), last/self.A)
        self.beta = Q(0) if last is None else Q(1, 2*last)
        self.end = 1+self.U*(1-4*self.beta)
        self.gap = 0
        self.ends = (self.end, self.end)
        self.G = 1/(1-5/self.A**2)
        self.W = self.G*(1-self.beta)/2
        self.T0 = (1-J*self.W/self.A**2)*(1-J/(3*self.A**2))
        self.T = self.G*(Q("1.5")-self.beta)/self.T0
        self.mult = self.U*(D-1)/(max(Q(".4"), 1-P/(3*D*D))*(1-(D-1)/self.A)**2)
        self.B = self.excess = self.mass = Q(0)

    def prices(self, l, r, z, V, Z, eta, cap):
        eps = (Z-1)/(1+root(1/V))**2
        assert eps < 1
        C = self.T0*max(0, 1-((self.T*r-1)/4+eps)/(1-eps/2))
        A = up(4*P/(2*self.A*l*l-9*P/self.A))
        y = self.G*r
        b = y*(Q("1.5")-self.beta)-C
        assert b >= 2*max(0, y-C)
        B = up(J*b/(2*self.D))
        if eta > y:
            cap = min(cap, up(A+max(0, J/(4*l)-A)*b/(b+eta-y)))
        # Keep the maxima separate when a packet straddles cells.
        self.B = max(self.B, B)
        self.excess = max(self.excess, cap-A-B)
        t = self.mult*self.W*r/z
        self.mass = max(self.mass, 1+min(t, root(t)+Q(1, S)))
        cost = Q(fill(self.D, ceil(S*self.B), ceil(S*self.excess), ceil(S*self.mass)), S)
        return A+B, cost


class Rotations:
    """One charge per signed residue, with a last possible time."""

    def __init__(self, k, lo, hi, v, b):
        assert 1 <= k <= 8 and 0 < lo <= hi <= 1 and 1 <= v <= b <= 2
        m = k*lo
        assert m >= 1 and ((lo == hi == Q(1, k) and b <= 1+hi) or
                           (b == 1 and k >= 2 and (k-1)*hi <= 1))
        self.gap, self.m, self.v = lo, m, v
        self.U, self.end = hi, 1+hi
        self.D = ceil((START+1)*lo/(1+lo))
        self.A = max(self.D/hi, (START+1)/(1+hi))
        self.G = 1/(1-5/self.A**2)
        self.B = v*(m+v)
        self.L = self.D*self.B
        self.W = self.G/self.B
        self.Y = J*self.W/self.D
        assert self.L >= 44 and self.D >= 22 and self.Y*b < self.A
        forward = self.G*(1/m+m/self.B)/((1-J*self.W/self.A**2)*(1-J/(3*self.A**2)))
        reverse = (1+(1-lo/b)*max(0, b*self.G/(m*(1-self.Y*b/self.A))-1))/(lo*(1-J/(3*self.D**2)))
        self.T = min(forward, reverse)
        limit = isqrt(floor(Q("1.05")*self.L))+1
        self.poles = range(-limit, limit)
        self.ends = [self.end]
        for p in self.poles:
            # Negative p denotes the upper sign with q = -p.
            self.ends.append(-p*b+(p+1)*lo if p < 0 else k*hi if p == 0 else self.end)

    def prices(self, l, r, z, V, Z, eta, cap):
        omega = self.G/eta
        assert 2*eta > 1 and omega < Q("1.05") and r <= 2
        base = self.Y*r
        yield base
        for p in self.poles:
            if p < 0:
                w = -p*self.v**2+self.m*max(0, -p*self.v-r)
            else:
                w = p*self.B+l*self.m
            w = min(w, self.L/2)
            tilt, bias = omega*r*r/w, w/self.L
            fee = max(0, cap-base)
            if tilt+bias < 1:
                fee = min(fee, J*max(0, tilt-bias)**2/(4*r))
            yield fee


def clock(box):
    """Propagate one floor through the full normalized rank interval."""
    D, A, W, T = box.D, box.A, box.W, box.T
    start = 1/T
    assert 1 < T < Q("1.51") and A*start >= 60 and box.end <= 2
    if D == 2:
        assert A >= 191 and 1+box.U <= Q("1.011") and W <= Q(".376")
        K0 = Q("11.2")
    else:
        assert A >= 96 and W <= Q(".501")
        K0 = Q("10.1")
    Kmax = K0+Q(22, 15)
    H = down(1-J*W/A**2-P*(1+box.U)*T*T/(2*D*A))
    width = (box.end-start)/CELLS
    assert width > 0 and 0 < H <= 1
    single = occupancy(A, 1, 0, width)
    repeated = occupancy(A, D, box.gap, width)
    stops = [min(CELLS, ceil((end-start)/width)) for end in box.ends]
    peaks = [0]*len(stops)
    loss = [0]*CELLS

    def moments(f):
        assert 0 < f <= 1
        return (f*f, *(up(max((1-c)**2, (f*f-c)**2/(f*f))) for c in CENTERS))

    sums = [start*x for x in moments(H)]
    rank, worst_v, worst_z = Q(START), Q(1), Q(1)

    def check(y, w, f, mass):
        nonlocal rank, worst_v, worst_z
        square, *fees = ((a+w*b)/y for a, b in zip(sums, moments(f), strict=True))
        V = up(1/square)
        Z = up(min((1+b/(2*c))**2 for b, c in zip(fees, CENTERS, strict=True)))
        rank, worst_v, worst_z = min(rank, mass), max(worst_v, V), max(worst_z, Z)
        assert axis(60, mass, V, Z, Q(1, 30)), (y, mass, V, Z)
        return V, Z

    f = H
    for i in range(CELLS):
        l, r = start+i*width, start+(i+1)*width
        z = root(f*f-Kmax*width/l)
        assert 0 < z <= H and A*l*z >= MIN_PRODUCT
        V, Z = check(r, width, z, A*l*z*z)
        K = K0+11*(Z-1)
        cap = up(K/(l*(z+root(z*z-Q(".1")*K/(A*l)))))
        eta = Q(799, 800)/(1+(Z-1)/4)
        prices = box.prices(l, r, z, V, Z, eta, cap)
        for j, (price, stop) in enumerate(zip(prices, stops, strict=True)):
            delta = ceil(S*price)-peaks[j]
            if delta <= 0 or stop <= i:
                continue
            peaks[j] += delta
            # Only the increment is new. After expiry keep its past cost.
            counts = repeated if j else single
            for t in range(i, CELLS):
                loss[t] += delta*counts[min(t+1, stop)-i]
        f = H-Q(div(loss[i], S), S)
        sums = [a+width*b for a, b in zip(sums, moments(f), strict=True)]
    if box.end < 1+box.U:
        # Proper cuts may stop one rank before full.
        check(box.end+1/A, 1/A, f, START*f*f)
    return rank, worst_v, worst_z


def packets():
    starts = (2, 3, 4, 5, 7, 11, 15, 18, 21, 24)
    for lo, hi in zip(starts, starts[1:]):
        yield Packets(lo, hi-1)
    yield Packets(starts[-1], None)


def rotations():
    for k in range(1, 8):
        u = Q(1, k)
        nodes = (Q(1), Q(9, 8), Q(3, 2), Q(2)) if k == 1 else (Q(1), 1+u)
        for l, r in zip(nodes, nodes[1:]):
            yield Rotations(k, u, u, l, r)
    for k in range(2, 9):
        nodes = (Q(1, k), Q(1, k-1))
        if k == 2:
            nodes = (Q(1, 2), Q(5, 8), Q(3, 4), Q(1))
        elif k == 3:
            nodes = (Q(1, 3), Q(5, 12), Q(1, 2))
        for l, r in zip(nodes, nodes[1:]):
            yield Rotations(k, l, r, Q(1), Q(1))


def uniform():
    constants()
    for name, count, boxes in (("packets", 10, packets()), ("rotations", 19, rotations())):
        rows = [clock(box) for box in boxes]
        assert len(rows) == count
        mass, V, Z = zip(*rows)
        scale = 10**6
        bounds = floor(min(mass)*scale), ceil(max(V)*scale), ceil(max(Z)*scale)
        print(f"PASS N>={START} {name}: {len(rows)} boxes, {len(rows)*CELLS} cells;",
              f"rank >=, V <=, Z <= {bounds}/{scale}")


def pressure(p, d, e, j, z, budget):
    """FLOW: bound E[(number preserved - 1)_+^2], with budget in units of 2 pi^2."""
    assert 1 <= j < d and z > 0
    den = d*e*j
    best = j*j*S
    for shift in (0, -1, 1):
        w = den
        for m in range(1, j+1):
            left = m*e*(p*j+shift) % den
            w = min(w, left, den-left-m*j)
        if w <= 0:
            continue
        kappa = max(2*S//5, S-div(987*w*w*S, 300*den*den))
        cost = j*budget*den**2+S*(shift*e*j)**2
        best = min(best, div(cost*S*S, kappa*z*w*w))
    return best


def block(n, d, e):
    """One true endpoint, one sweep. Rational geometry, then integer grid units."""
    M, D, p = n//d*d, d*e, -pow(e, -1, d) % d
    a = min(M, e)
    assert GATE <= n < START and 2 <= d < e <= n and n+1 == a+d
    c, L = 1-P/(2*a*a), Q(D, M)
    x = (d-1)/(d-2+L)
    assert 0 < x < 1 and x*(L-x) == (1-x)*(d-1+x) <= min(L-2*x, d-2+2*x)
    loss = x*(L-x)/(D*D*c)
    E = J*loss
    assert d*c*(1-d*E) > 1
    T = (x/e+(L-x)/(D*c*(1-d*E)))/(1-J/(3*e*e))
    if d >= 3:
        b = (e-d)*E
        assert b < 1
        T = min(T, (1+(1-Q(d, e))*max(0, Q(e, M)/(c*(1-b))-1))/(d*(1-J/(3*d*d))))
    assert e*T >= 1 and c >= Q(3, 4) and 9*n >= 16*d
    first = 1+floor(1/T)
    H = floor(S*(1-(d-1)*E-n*P*T*T/(2*d)))
    assert 1 <= first <= n and 0 < H <= S
    r = 1-E
    sep = 2*Q("3.14159")*r*(1-Q(1, e))*(1-P/(6*d*d))/d
    if d == 2:
        z0 = (1-2*E)*(1-J/(3*e*e))*Q("3.14159")*D*M*c/(e*J)
    else:
        z0 = 2*r*r*(1-Q(2, e))/(d*E)
    assert z0 > 2 and sep > 0
    chord_cost = ceil(S*Q("7.3")*(2*E/sep)**2)
    overhead = ceil(S*Q("3.6")/(18*z0*(z0-Q("1.2"))))
    slope, gain, X = ceil(T*S), floor(S*(1-d*E)*(1-J/(3*e*e))), ceil(S*loss)
    dx = (max(x, 1-x)/D)**2
    bend, offset = ceil(S*(loss+dx/c)), floor(S*dx)
    u, v = x.numerator, x.denominator
    den, pole = D*v, e*v
    width = min(3, d-1)
    floors, scales, offers = [H], [S], []
    fees, square = [0]*3, 0
    run = 0
    for h in range(first, n+1):
        i = h-first
        f, scale = floors[i], scales[i]
        assert 0 < f <= scale <= S and h*f >= MIN_PRODUCT*S, (n, d, e, h, f)
        copies = first if not i else 1
        square += copies*f*f
        for j, t in enumerate(GRID):
            fees[j] += copies*max((S-t)**2, div((f*f-t*S)**2, f*f))
        V = div(h*S**3, square)
        tax = min(div(b, 2*t*h) for b, t in zip(fees, GRID, strict=True))
        Z = div((S+tax)**2, S)
        eta = 799*4*S*S//(800*(3*S+Z))
        rho = f*S//scale
        mass = h*rho*rho//S
        leak = div((18*S+h*V)*overhead, S)
        chord = axis(h, mass, V, Z, leak, S)

        left = (h*p % d)*e
        right, point = left+h, left*v+h*u
        assert 0 <= left < right <= D and 0 < point < den and eta > 0
        near = min(point, den-point)
        margin = point*(den-point)*S//den**2-h*h*div(bend*S-offset*eta, eta)
        assert chord or margin > 0, (n, d, e, h, mass, V, Z, leak, margin)
        if h == n:
            return i+1, "chord" if chord else "tilt"

        # The two stopped prices are in units of 2 pi^2 until converted to A,B.
        err = div((Z-S)*S*S, (S+isqrt(square//h))**2)
        assert err < S
        C = max(0, gain-div(gain*(max(0, h*slope-S)+4*err), 4*S-2*err))
        mid = max(0, h*X+div(u*(h*u*S-C*pole), d*pole*pole))
        end = max(0, div(h*S-C*e, d*e*e))
        raw_a, raw_b = div(200*S, 200*h*h-9*987), max(mid, end)
        A, B = div(1974*raw_a, 100), div(1974*raw_b, 100)
        cap = S
        if chord:
            K = 10*S+11*(Z-S)+h*h*chord_cost+div(2*h*leak, 5)
            assert K < 10*mass
            cap = min(cap, div(S*K, h*(rho+isqrt(rho*rho-div(S*K, 10*h)))))
        far = near >= 2*h*v
        turn, cost = eta*near*near, h*h*X*den*den
        if margin > 0:
            if far and turn >= cost:
                cap = min(cap, div(1974*h*X, 100))
            else:
                side = right if 2*point <= den else D-left
                ratio = max(div(S*side, D), S-margin*den//near)
                cap = min(cap, div(1974*ratio**2, 400*h*S))
            step = max(0, div(1974*S, 400*h)-A)
            mix = 0
            for b, w in ((mid, margin), (end, right*(D-right)*S//(D*D))):
                if b:
                    mix = max(mix, div(step*h*b*S, h*b*S+eta*w))
            cap = min(cap, A+mix)

        # Use the full cut, known to be preserved, as the final packet endpoint.
        tail = n-h <= width
        if tail and cap > A+B:
            z = f-div(scale*cap, S)
            budget = min(n*X, raw_a+raw_b+(n-h)*X)
            t = pressure(p, d, e, n-h, z, budget)
            if t < S:
                cap = min(cap, A+div(B*S, S-t))
        base = min(cap, A+B)
        offers.append((base, cap-base, B, raw_a+raw_b))
        best, start = f*S-scale*cap, i
        if not tail and i:
            j = min(width, i)
            packet = offers[i-j:]
            excess = max(row[1] for row in packet)
            if excess:
                Bmax = max(row[2] for row in packet if row[1])
                budget = min(h*X, max(row[3] for row in packet)+j*X)
                t = pressure(p, d, e, j, f, budget)
                charge = fill(j+1, Bmax, excess, S+min(t, 1+isqrt(t*S)))
                price = sum(row[0] for row in packet)+charge
                proposal = floors[i-j]*S-scales[i-j]*price
                if proposal > best:
                    best, start = proposal, i-j

        run = run+1 if far and turn >= 2*cost else 0
        if run >= 2:
            j = i+1-run
            price = div(1974*X*((2*h+1-run)*run+2*h), 400)
            proposal = floors[j]*S-scales[j]*price
            if proposal > best:
                best, start = proposal, j
        nxt = min(f, best//S)
        assert nxt > 0, (n, d, e, h, best)
        total = (first+start)*scales[start]**2*H*H+S*S*((i-start)*floors[start]**2+nxt*nxt)
        scales.append(1+isqrt((total-1)//((h+1)*H*H)))
        floors.append(nxt)
    raise AssertionError((n, d, e))


def finite():
    counts = Counter()
    ranks = 0
    for n in range(GATE, START):
        for d in range(2, n):
            for e in range(max(d, n-d)+1, n+1):
                if min(n//d*d, e)+d == n+1 and gcd(d, e) == 1:
                    length, reason = block(n, d, e)
                    counts[reason] += 1
                    ranks += length
    assert counts == {"chord": 9729, "tilt": 125} and ranks == 673399
    print(f"PASS N={GATE}..{START-1}: {sum(counts.values())} groups, {ranks} ranks", counts)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--tail", action="store_true", help="only the uniform proof")
    args = parser.parse_args()
    uniform()
    if not args.tail:
        finite()
