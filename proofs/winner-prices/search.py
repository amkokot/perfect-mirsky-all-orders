"""Optional floating-point proposer. Writes a NEW file, never a proof verdict."""
import json
from math import cos, pi
from pathlib import Path
import sys

import cvxpy as cp
import numpy as np

from verify import ROWS, SCALE


def propose(row):
    M, e, h, b, g, extra, T = row
    L = pi*(1-1/M)
    c, D = cos(pi/M), cos(pi/e)
    roots = np.exp(2j*pi*np.arange(h)/h)
    U = np.array([roots**j for j in range(h)])
    f = h*(c-np.cos(2*pi*np.arange(h)/h-L))
    F = np.diag(f)
    p, q = cp.Variable(h, nonneg=True), cp.Variable(h, nonneg=True)
    w = -p+np.exp(-1j*L)*q
    v = D*p+c*q
    A = cp.Variable((h, h), hermitian=True)
    B = cp.Variable((h, h), hermitian=True)
    fee = cp.Variable(nonneg=True) if extra else 0
    delta = cp.Variable()
    cons = [p[h//2] == 1, p <= 10, q <= 10, cp.diag(A+B) == v+extra*fee*f/h]
    prices = []
    for l in range(h+2+bool(extra)):
        ext = l > h and not T
        if l < h:
            z = U[l]
            score = cp.reshape(w, (h, 1), order="C")@z[None, :]
            H = A+cp.multiply(np.outer(z.conj(), z), B)-(score+score.H)/2
        elif l == h:
            H = B
        elif T:
            score = cp.reshape(w, (h, 1), order="C")@(-h*np.eye(h)[0:1])
            H = A-(score+score.H)/2
        else:
            H = A

        if not g:
            x = cp.Variable(nonneg=True)
            prices.append(x)
            H = H+x*F
        if T or g:
            a = cp.Variable(h, nonneg=True)
            prices.append(a)
            mark = U.conj().T@cp.diag(a)@U
            if T:
                H += float(T*T)*mark+h*h*(2*c*x-cp.sum(a))*np.diag(np.eye(h)[0])
            else:
                H += cp.sum(a)*F+float(g)*mark
        if ext:
            beta = cp.Variable(nonneg=True)
            prices.append(beta)
            H += (beta-(fee if l == h+2 else 0))*F
            W = cp.reshape(-w/2, (h, 1), order="C")
            bottom = cp.reshape(beta*float(g if l == h+2 else b), (1, 1), order="C")
            H = cp.bmat([[H, W], [W.H, bottom]])
        cons.append(H >> delta*np.eye(H.shape[0]))

    problem = cp.Problem(cp.Maximize(delta), cons)
    problem.solve(solver="CLARABEL", max_threads=1, tol_gap_abs=1e-7)
    if delta.value is None or delta.value < .00005:
        raise ArithmeticError((row, problem.status, delta.value))
    nums = [*p.value, *q.value]
    if extra:
        nums.append(fee.value.item())
    for i in range(h):
        nums.append(A.value[i, i].real)
        for j in range(i+1, h):
            for mat in (A.value, B.value):
                nums.extend([mat[i, j].real, mat[i, j].imag])
    for x in prices:
        nums.extend(x.value.flatten())
    return [round(float(t)*SCALE) for t in nums], delta.value


if __name__ == "__main__":
    if len(sys.argv) != 2 or Path(sys.argv[1]).exists():
        raise SystemExit("Usage: search.py NEW_OUTPUT.json")
    table = {}
    for key, row in ROWS.items():
        table[key], estimate = propose(row)
        print(key, "proposed margin", estimate, flush=True)
    with Path(sys.argv[1]).open("x", encoding="ascii", newline="\n") as out:
        out.write("{\n"+",\n".join(json.dumps(k)+": "+json.dumps(a) for k, a in table.items())+"\n}\n")
