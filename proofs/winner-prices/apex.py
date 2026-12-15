"""One-angle rank bounds in APEX.txt. Does not run the cited chord or residual kernels."""
import argparse
from collections import Counter
from math import isqrt
from pathlib import Path
import sys

if not __debug__:
    raise SystemExit("Assertions required; omit -O and -OO.")

sys.path.insert(0, str(Path(__file__).resolve().parent))
import roots
from verify import PI, Q


def constants():
    lo, hi = Q("3.14159"), Q("3.14160")
    assert lo < PI-Q("2e-24") < PI+Q("2e-24") < hi
    loss = Q("19.8")
    assert 2*hi**2/(1-hi**2/7200) < loss
    for m, charge, factor in ((60, loss/7200, Q(".99")), (30, loss/3600, Q(".98"))):
        assert factor*loss < 2*lo**2*(1-charge)*(1-(2*hi/m)**2/6)
    assert hi**2/(2*Q(".66")**2) < 12 and loss/2+12 < 22 and 2*hi**2 < 24

    r = 1-loss/21600
    assert 2*lo*r*Q(59, 60)*(1-hi**2/54) > 5
    assert 4*r*r*Q(58, 60) > Q("3.8") > 2*loss*Q(".095")
    assert 2/Q(".19")/60 < Q(".176")
    f = Q("3.6")*(Q(1, 40)+Q("1.4")/20)/(1-Q("1.2")/684)
    assert f < Q(".343") and f*Q(".176")/684 < Q(1, 100) and f/Q(".99") < Q(".35")
    extra = Q("6.9")*Q(".132")**2+Q(".61")*Q(".35")*Q(".176")**2
    assert 10+22*Q(".105")+extra < Q("12.5")
    B = Q(".096")
    assert hi/33 < B and 1-B**2/(6*(1-B**2)) > Q(".998")
    assert loss*(1+Q(".105")/4) < Q("1.032")*2*lo**2*Q(".998")
    assert hi**2/2 < Q("4.94")

    # Cubic prices, then the two sums over paired reciprocal squares.
    assert Q("1.032")*(Q(1, 25)+Q(3, 225))/2 < Q(".03")*Q(".97")
    assert Q("1.032") < Q(".97")*Q("1.07")
    assert Q("9.88")*Q("1.032")**2 < Q("10.6")
    assert Q("12.5")*Q("1.07")**2 < Q("14.5")
    assert Q("1.07")*Q(".93") < 1 and Q("1.07")*Q("1.5")**2 < Q("2.5")
    assert hi**2/12-Q(1, 4) < Q(".575")
    tail = Q(".575")-Q(5, 16)
    assert tail+Q(4, 49)+Q(4, 25) < Q(".505")
    assert Q("10.6")*(Q(".505")+1/Q("1.07")**2) < Q("14.7")
    assert Q("10.6")*Q(".505") < Q("5.4")
    assert 25/Q(".93") < 27 and 25/Q("1.5") < 17
    assert Q("10.6")*tail+Q("3.9")/16 < Q("3.1")
    assert Q(450, 13) > 34 and Q(27, 7)*136/450**2 < Q(".003")
    assert Q("1.35")**3 < 8*Q(".35") and Q(".66")*225*Q(".30") > 33


START, SWITCH, LAST = Q(".66"), Q(".93"), Q("1.5")


def price(y, interior):
    # Use the polynomial of the OPEN cell at both ends, including at jumps.
    if interior < START:
        return Q(0)
    if interior < SWITCH:
        return Q("10.6")*y+Q("14.7")*y**3
    if interior < LAST:
        return 27+Q("5.4")*y**3
    return 44+Q("3.1")*y**3


def profile(v, d):
    """Bounds for peak squared loss, inverse mean and reciprocal product."""
    large = v == 1
    m, b = (Q("1.35"), Q("-.35")) if large else (Q(1), Q(0))
    nodes = {Q(0), Q(1)}
    for t in (START, SWITCH, LAST):
        for s in (t/(1+v), (t-b)/m):
            if 0 < s < 1:
                nodes.add(s)
    nodes = sorted(nodes)
    w, c = (1+v)/450, Q(".85")
    integral = mean = fee = peak = Q(0)
    for l, r in zip(nodes, nodes[1:]):
        mid, half = (l+r)/2, (r-l)/2
        first = [price((1+v)*s, (1+v)*mid) for s in (l, r)]
        second = [price(m*s+b, m*mid+b) for s in (l, r)]
        end = integral+half*sum(second) if not large else Q(0)
        for s, p, q, area in zip((l, r), first, second, (integral, end), strict=True):
            if large:
                u = Q(".003")+w*(Q("9.9")*max(0, 4*s*s-START**2)+p+q)
            else:
                u = (w*(44*v+24)+Q("9.9")*max(0, s*s-START**2)+area)/d
                u += w*(p+q+Q("9.9")*(2+v)*s*s)
            assert peak <= u < Q(".70")
            peak = u
            mean += half*u
            fee += half*max((1-c)**2, (1-u-c)**2/(1-u))
        integral = end
    scale = Q(451, 450)
    assert scale*mean < Q(1, 5)
    return len(nodes)-1, peak, 1/(1-scale*mean), (1+scale*fee/(2*c))**2


def tail(verbose):
    constants()
    for v, d, cells, bounds in (
            (Q(1, 12), 25, 5, (700, 1152, 1104)),
            (Q(".35"), 34, 5, (652, 1172, 1100)),
            (Q(1), None, 6, (610, 1245, 1097))):
        count, *values = profile(v, d)
        assert count == cells
        assert all(1000*x < limit for x, limit in zip(values, bounds, strict=True))
        if verbose:
            print(f"PASS through d/a={v}: {cells} trapezoids; peak, V, Z below {bounds}/1000")


S = 10**10
SS = S*S
C = 17*S//20


def up(p, q):
    return -(-p//q)


def fee(square):
    return max((S-C)**2, up((square-C*S)**2, square))


def trial(n, d, e):
    M = n//d*d
    a = min(M, e)
    assert n+1 == a+d and 2 <= d < e <= n
    if d == 2 or a < 60:
        return "domain"
    k = up(99*M*e*(M+e), 100*(M*M+M*e+e*e))
    if d >= 30:
        k = max(k, up(49*d*(M+e), 50*(M+2*e-d)))
    assert 40 <= k <= n and 100*k >= 66*a
    b = S-up(S*(22*d+12*a), d*a*a)
    assert b > 0 and k*b*b >= 33*SS
    mass, cost = k*b*b, k*fee(b*b)
    p = -pow(e, -1, d) % d
    D = d*e*(M+e)
    for h in range(k, n):
        q = h*p % d
        end = min(q*e, (d-q)*e-h)
        w = q*e*(M+e)+h*M
        W = min(w, D-w)
        assert end >= 0 and W > 0
        nxt = isqrt(b*b-up(25*SS, 2*h))
        if 125*W*(D-W) > 129*h*h*D:
            # (1.032 h^2/W - end/(de))_+ = num/den.
            num = max(0, 129*h*h*d*e-125*W*end)
            den = 125*W*d*e
            gap = up(99*h*S, 5*D)+up(247*S*num*num, 50*h*den*den)
            nxt = max(nxt, b-gap)
        b = nxt
        square = b*b
        if (h+1)*square < 33*SS:
            return "rank"
        mass += square
        cost += fee(square)
    if 5*mass < 4*n*SS:
        return "mean"
    base = 2*n*C*S
    if 200*(base+cost)**2 > 221*base**2:
        return "product"
    return "apex"


def finite(emit):
    groups, _ = roots.layer(40, 450)
    assert (len(groups), sum(groups.values())) == (69263, 2841734)
    results = {key: trial(*key) for key in sorted(groups)}
    counts = Counter(results.values())
    weights = Counter()
    for key, result in results.items():
        weights[result] += groups[key]
        n, d, e = key
        assert result == "apex" or n < 194 or d < 17, key
    assert counts == {"apex": 59029, "domain": 2630, "rank": 4961, "mean": 582, "product": 2061}
    assert weights == {"apex": 2729171, "domain": 30730, "rank": 28837, "mean": 29225, "product": 23771}
    assert results[193, 97, 98] == "mean"
    if emit:
        for key, result in results.items():
            if (result == "apex") == (emit == "apex"):
                print(*key)
        return
    for label in ("apex", "domain", "rank", "mean", "product"):
        print(f"{label}: {counts[label]} groups, {weights[label]} incidences")
    print("PASS 194..449 with d>=17; residual before WINDOW (no native proof run)")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--tail", action="store_true", help="only the uniform estimates")
    mode.add_argument("--emit", choices=("apex", "residual"), help="print just the selected N d e triples")
    args = parser.parse_args()
    tail(args.emit is None)
    if not args.tail:
        finite(args.emit)
