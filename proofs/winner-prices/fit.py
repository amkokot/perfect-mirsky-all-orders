"""Untrusted numerical proposals for physical prices; no solver in exact replay."""
import argparse
import json
import os
from pathlib import Path

for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np
from scipy.optimize import minimize
import balance as b


def complex_array(values):
    a = np.asarray(values, dtype=float)
    return a[..., 0]+1j*a[..., 1]


def herm(A):
    return (A+A.conj().swapaxes(-1, -2))/2


def price_map(X, Z, forms):
    n, m = X.shape
    s, k = n*n+len(Z), len(forms)
    h = (2*n+1)*m*m
    q = h+2*n*m
    diag, off = np.diag_indices(m), np.triu_indices(m, 1)
    wscale = np.linalg.norm(X)*np.sqrt(1+len(Z)/n)

    def decode(p):
        data = p[:h].reshape(2*n+1, -1)
        mats = np.zeros((len(data), m, m), complex)
        mats[:, diag[0], diag[1]] = data[:, :m]
        a, c = np.hsplit(data[:, m:], 2)
        mats[:, off[0], off[1]] = (a+1j*c)/np.sqrt(2)
        mats[:, off[1], off[0]] = (a-1j*c)/np.sqrt(2)
        A, B = mats[:n]/np.sqrt(n), mats[n:2*n]/np.sqrt(n)
        T = mats[-1]/np.sqrt(len(Z)+1)
        a, c = np.hsplit(p[h:q].reshape(n, -1), 2)
        W = (a+1j*c)/wscale
        return W-W.mean(0), A-A.mean(0)+T/n, B-B.mean(0), p[q:].reshape(s, k)

    def forward(p):
        W, A, B, weights = decode(p)
        H = np.empty((s, m, m), complex)
        edges = A[:, None]+B[None, :]-herm(W.conj()[:, None, :, None]*X[None, :, None, :])
        H[:n*n] = edges.reshape(n*n, m, m)
        H[n*n:] = herm(Z[:, None, None]*(W.conj().T@X))-A.sum(0)
        return H+(weights@forms.reshape(k, -1)).reshape(H.shape)

    def adjoint(H):
        edges = H[:n*n].reshape(n, n, m, m)
        A, B = edges.sum(1), edges.sum(0)
        T = A.mean(0)-H[n*n:].sum(0)
        W = X@np.einsum("a,alk->lk", Z, H[n*n:])-np.einsum("jl,ijlk->ik", X, edges)
        W = (W-W.mean(0))/wscale
        mats = np.concatenate([(A-A.mean(0))/np.sqrt(n), (B-B.mean(0))/np.sqrt(n),
                               T[None, :, :]/np.sqrt(len(Z)+1)])
        upper = mats[:, off[0], off[1]]*np.sqrt(2)
        grad = np.column_stack([mats[:, diag[0], diag[1]].real, upper.real, upper.imag])
        weights = (H.reshape(s, -1)@forms.conj().reshape(k, -1).T).real
        return np.concatenate([grad.ravel(), np.column_stack([W.real, W.imag]).ravel(),
                               weights.ravel()])

    return q, q+s*k, forward, adjoint, decode


def pack(W, A, B, weights):
    vals = []
    for row in W:
        for z in row:
            vals.extend([z.real, z.imag])
    for H in [*A, *B]:
        for i, row in enumerate(H):
            vals.append(row[i].real)
            for z in row[i+1:]:
                vals.extend([z.real, z.imag])
    vals.extend(weights.ravel())
    return [int(round(v*b.SCALE)) for v in vals]


def propose(X, Z, forms, mix, steps=1400):
    K, z, constraints = map(complex_array, (X, Z, forms))
    # Whiten the centered basis and the absolute spectrum of a joint cost.
    U = np.linalg.inv(np.linalg.qr(K)[1])
    joint = sum(a*F for a, F in zip(mix, constraints))
    w, V = np.linalg.eigh(U.conj().T@joint@U)
    U = U@V/np.sqrt(np.maximum(abs(w), .002))
    H = U.conj().T@constraints@U
    norms = np.linalg.norm(H, axis=(1, 2))
    q, size, forward, adjoint, decode = price_map(K@U, z, H/norms[:, None, None])
    I = np.eye(K.shape[1])

    def loss(p):
        eig, vec = np.linalg.eigh(forward(p)-I)
        residual = (vec*np.minimum(eig, 0)[:, None, :])@vec.conj().swapaxes(-1, -2)
        return np.vdot(residual, residual).real/2, adjoint(residual)

    def stop(p):
        if np.linalg.eigvalsh(forward(p)).min() > .90:
            raise StopIteration

    result = minimize(loss, np.zeros(size), jac=True, method="L-BFGS-B", callback=stop,
                      bounds=[(None, None)]*q+[(0, None)]*(size-q),
                      options=dict(maxiter=steps, ftol=1e-12, gtol=1e-10, maxcor=12))
    if not np.linalg.eigvalsh(forward(result.x)).min() > .5:
        raise ArithmeticError(f"No strict proposal: {result.message}, loss {result.fun}")
    W, A, B, weights = decode(result.x)
    T = np.linalg.inv(U)
    return pack(W@T, T.conj().T@A@T, T.conj().T@B@T, weights/norms)


def matching_weights(n, h, cap):
    from odd import costs, ring_pair
    X = b.marks(n)
    _, F, T = ring_pair(X, h, cap)
    U = np.linalg.inv(np.linalg.qr(complex_array(X))[1])
    F = U.conj().T@complex_array(F)@U
    t = np.arange(1, 100)[:, None, None]/100
    result = []
    for _, _, K in costs(n, h, T):
        G = U.conj().T@complex_array(K)@U
        margins = np.linalg.eigvalsh(t*F+(1-t)*G)[:, 0]
        result.append(int(margins.argmax()+1) if margins.max() > .000002 else 0)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    target = parser.add_mutually_exclusive_group()
    target.add_argument("--order", type=int, choices=[9, 10, 11, 12], default=10)
    target.add_argument("--fifth", type=int, choices=[8, 9], help="other denominator at order 12")
    target.add_argument("--fourth", type=int, choices=[9, 11], help="other denominator at order 11")
    target.add_argument("--relay", action="store_true", help="(5,7) at order 11")
    target.add_argument("--third", type=int, choices=[10, 11], help="first third-root shard at order 11")
    target.add_argument("--mixed", type=int, choices=[10, 11], help="mixed 3+6 shard at order 11")
    target.add_argument("--triple", type=int, choices=[10, 11], help="three triangles at order 11")
    target.add_argument("--cubic9", action="store_true", help="(3,7) at order 9")
    target.add_argument("--cubic10", action="store_true", help="(3,8) at order 10")
    target.add_argument("--thirteen", action="store_true", help="direct (5,9) at order 13")
    target.add_argument("--ten", type=int, choices=[4, 5], help="(4,7) or (5,6) at order 10")
    target.add_argument("--pentagons9", type=int, choices=[6, 7, 8], help="other denominator at order 9")
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error("provide a new output path")
    table = {}
    if args.pentagons9 == 6:
        import clipped9
        cases = clipped9.cases()
    elif args.pentagons9:
        import pentagons9
        cases = pentagons9.cases(args.pentagons9)
    elif args.ten:
        import ten
        cases = ten.cases(args.ten)
    elif args.thirteen:
        import thirteen
        cases = thirteen.cases()
    elif args.cubic9:
        import cubic9
        cases = cubic9.cases()
    elif args.cubic10:
        import cubic10
        cases = cubic10.cases()
    elif args.triple:
        import triple
        cases = triple.cases(args.triple)
    elif args.mixed:
        import thirds
        cases = thirds.mixed(args.mixed)
    elif args.third:
        import thirds
        cases = thirds.first(args.third)
    elif args.relay:
        import relay
        cases = relay.cases()
    elif args.fourth:
        import fourths
        cases = fourths.cases(args.fourth)
    elif args.fifth == 8:
        from rings8 import cases8
        cases = cases8()
    elif args.fifth == 9:
        from rings import cases9
        cases = cases9()
    elif args.order in (9, 11):
        n = args.order
        if n == 9:
            from odd import CAP9 as cap, cases9 as cover
        else:
            from order11 import CAP11 as cap, cases11 as cover
        table = {f"mix-{h}": matching_weights(n, h, cap) for h in (n, n-2)}
        cases = ((name, b.marks(n), b.corners(n), forms)
                 for name, forms in cover(table.copy()))
    elif args.order == 12:
        from order12 import cases12
        cases = cases12()
    else:
        cases = b.cases10()
    for name, X, Z, forms in cases:
        print("Searching", name, flush=True)
        if args.pentagons9:
            mix = [1] if len(forms) == 1 else [.8, .2]
            if len(forms) == 3:
                mix = [.8, .1, .1]
            elif len(forms) == 4:
                mix = [.8, .1, .05, .05]
        elif args.thirteen:
            if name.startswith(("lace-", "fuse-")):
                mix = [.8, 0, .2]
            elif name.startswith("squares-low-"):
                mix = [.8, .1, .05, .05]
            else:
                mix = [.8, .1, .1] if "-low-" in name or name.startswith("squares-") else [.8, .2]
        elif args.cubic9 or args.cubic10:
            if name.startswith(("pair-", "triple-")):
                mix = [.8, 0, .2]
            else:
                mix = [.8, .1, .1] if name.startswith("five-low-") else [.8, .2]
        elif args.triple:
            mix = [.8, 0, .2]
        elif args.mixed:
            mix = [.8, .1, .1] if name.startswith(("small-", "high-")) else [.8, 0, .2]
        elif args.fourth or args.third:
            if "-fuse-" in name or "-lace-" in name:
                mix = [.8, 0, .2]
            else:
                mix = [.8, .1, .1] if "-low-" in name else [.8, .2]
        elif args.fifth or args.relay or args.ten:
            if name.startswith(("lace-", "fuse-")):
                mix = [.8, 0, .2]
            elif name.startswith("twice-low-"):
                mix = [.8, .1, .05, .05]
            elif name.startswith(("two-low-", "four-low-", "oct-low-", "tri-low-", "twice-mid-", "relay-", "weak-low-")):
                mix = [.8, .1, .1]
            elif name.startswith("direct-"):
                mix = [1]
            else:
                mix = [.8, .2]
        elif name.startswith("double-"):
            mix = [.8, .2, .2/3] if name == "double-small" else [.8, .1, .1]
        elif name.startswith("match-"):
            mix = [.68, .32]
        else:
            t = .82 if name.startswith("edge") else (.78 if args.order == 10 else .8)
            mix = [t, 1-t]
        data = propose(X, Z, forms, mix)
        b.check(X, Z, forms, data)
        table[name] = data
    with args.output.open("x", encoding="ascii") as out:
        json.dump(table, out, separators=(",", ":"))
        out.write("\n")
