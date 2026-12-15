"""Optional, untrusted proposals for unified.py. Requires NumPy and SciPy."""
import argparse
import json
from pathlib import Path

import fit
import numpy as np
from scipy.optimize import minimize_scalar
import unified as u


def propose(name, X, Z, forms):
    H = fit.complex_array(forms[:2])
    norms = np.linalg.norm(H, axis=(1, 2))
    F, E = H/norms[:, None, None]
    result = minimize_scalar(lambda t: -np.linalg.eigvalsh(t*F+(1-t)*E)[0],
                             bounds=(0, 1), method="bounded")
    if result.fun < -1e-7:
        ray = np.array([result.x, 1-result.x])/norms
        data = [int(round(k)) for k in ray*1e5/(-result.fun)]
        if max(data) <= u.b.LIMIT:
            return data

    mix = [.8, .2]
    if name.startswith("10-3-") and len(forms) > 3:
        mix = [.8, 0, .2]
    elif ":pair-" in name:
        mix = [.8, .2, .1]
    elif "-box-" in name:
        mix = [.7, .1, .2]
    elif name.startswith("7-4-5:5+1+1:"):
        mix = [.75, .15, .1]
    elif name.startswith("10-") and len(forms) == 3:
        mix = [.8, .1, .1]
    elif name.startswith("9-"):
        if ":two-" in name:
            mix = [.8, .1, .05, .05]
        elif len(forms) in (3, 6):
            mix = [.8, .1, .1]
    return fit.propose(X, Z, forms, mix, steps=1800)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    u.options(parser)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error("provide a new output path")
    records = []
    previous = None
    for key, X, Z, forms in u.cases(args.nine, block=args.block):
        sector = key.split(":")[0]
        if sector != previous:
            print("Searching", sector, flush=True)
            previous = sector
        try:
            data = propose(key, X, Z, forms)
            u.check(X, Z, forms, data)
        except (ArithmeticError, AssertionError) as error:
            raise ArithmeticError(f"Failed at {key}") from error
        records.append(json.dumps([key, data], separators=(",", ":")))
    with args.output.open("x", encoding="ascii", newline="\r\n") as dest:
        dest.write("[\n"+",\n".join(records)+"\n]\n")
    print("Wrote", len(records), "verified proposals")
