# Perfect–Mirsky holds for every order N ≠ 5

The Perfect–Mirsky equality identifies the individual eigenvalue region of doubly stochastic matrices with the union of the regular root polygons of orders at most N. This repository accompanies the proof for every positive order except five.

[Read the manuscript](manuscript/main.pdf) · [LaTeX source](manuscript/main.tex) · [Reproduce the exact checks](REPRODUCING.md)

The exposition is being developed into a complete research draft, and work is ongoing to simplify the proofs.

## Reading the proof

The main argument follows a sector between consecutive roots as the order increases. Most boundaries persist across several orders, allowing one exclusion to cover a block. Fourier assignment certificates cover the small sectors. Angular and radial budgets give the prefix argument for larger orders, including a uniform rescaling that covers arbitrarily large orders.

The appendices give the polygon comparison, the common analytic estimates, the exact finite assignment and the source dependencies.

## Files

| Path | Contents |
| --- | --- |
| [manuscript/](manuscript/) | PDF, pdfLaTeX source and figure |
| [proofs/winner-prices/](proofs/winner-prices/) | All-order composition, Fourier certificates and uniform large-order checker |
| [proofs/prefix-selection/](proofs/prefix-selection/) | Finite angular proofs and checkers at source revision 0bdcfc09 |
| [proofs/small-orders/](proofs/small-orders/) | Earlier small-order cut arguments at source revision 32f9b506 |
| [PROVENANCE.json](PROVENANCE.json) | Original revisions, Git blob identities and SHA-256 hashes for every proof input |
| [tools/verify.py](tools/verify.py) | Entry points for the packaged exact checks |
| [submission/hexagon-source.zip](submission/hexagon-source.zip) | Source upload containing main.tex and its figure |
| [submission/SUBMISSION.md](submission/SUBMISSION.md) | Metadata and author-supplied fields |

The proof directories preserve the source snapshots byte for byte. The manuscript's source ledger specifies the arguments used in this composition. PROVENANCE.json binds each file to its original revision.

## Quick start

Python 3.10 or later supplies the standard-library checks. Finite angular replays also use a C++17 compiler.

    python3 -I -S -B tools/verify.py inventory
    python3 -I -S -B tools/verify.py index
    python3 -I -S -B tools/verify.py fourier
    python3 -I -S -B tools/verify.py upper

For the full sequence and individual finite cases, see [REPRODUCING.md](REPRODUCING.md). The release tag submission-draft-v1 fixes the snapshot cited by the manuscript.

To compile, run the following from the manuscript directory.

    latexmk -pdf -interaction=nonstopmode -halt-on-error main.tex

The optional figure renderer uses NumPy and Matplotlib.

## AI assistance

AI systems assisted the research and preparation of the manuscript and verification material. Human contributors will be named in the author fields before the Hexagon deposit.
