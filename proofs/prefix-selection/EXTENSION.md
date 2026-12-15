# Extension to 150–159

The proof in this folder extends to all ten additional orders. This gives
a **direct computer-assisted proof candidate at every order 150–254**.
Together with the established project chain from 255 and the cited
large-order preprint it proposes 150 as an upper bound on the cutoff.
The new extension requires its own independent review.

## Replay

From this directory with g++ on PATH and Python 3.12, run

```sh
python3 -I -S -B extend.py
```

The driver checks five pinned files from commit
`02ef1b572064a3e96bc317c59db124ec7bd24cfe`, changes explicit constants
and builds two temporary kernels. Neither mpmath nor network access
is required. Assertions must stay on. The options `upper` or `lower`
run just the corresponding half.

## Changes to the proof

Keep all of [the geometric argument](PROOF.txt), [prefix proof](PREFIX.txt)
and [grouping argument](UPPER.txt) with the following changes.

1. Recompute the scalar tests at the lower order corner 150, using
   exactly the rows in extend.py. The last entry of each row is the
   angular tolerance in hundredths. The low-denominator rows take
   dt=.331, the higher-denominator rows .330. All other analytic
   parameters stay fixed. In particular use the corresponding p bounds
   .05 and .09 in their respective arguments. The ordinary low rows
   now check h0 rho>=81, aa<.039 and theta0>=.81, hence theta0-aa>.77.
   The rational arcsine series with the same geometric tail is checked
   up to input .76. No use is made of a sign imported from order 160.
2. **Full prefix only.** At h=n no draw can cross, so the lost mass
   Gamma and the leaving fraction are both zero. In section D of
   PREFIX.txt the unsplit bilinear identity now gives
   $|1-\lambda^2| |M_2|\le x$. The first factor estimate in the
   bound for $b|M_2|^2$ therefore uses $x^2/|1-\lambda^2|$ directly.
   Replace $1+V_1 n/22$ in F by 1. This is the only relaxation in the
   two extra rows called terminal. Their C++ test explicitly requires
   h=n and the usual physical inputs. They never cap a proper gap,
   and are absent from the simultaneous higher-denominator calculation.
3. For d>=16 use all high rows at all permitted ranks, including the
   additional rows allowing larger V at reached moments. The previous
   attempt missed four consecutive-parent groups at 151,153,155,157.
   The new upper calculation uses the same endpoint grouping with the
   maximum in 150..159. The first low attempts left panels open near
   d=2 and 3. No inference is made from those refusals or from probes
   farther below 150.

## Receipts

The 10 first chords, 710 lower-denominator chambers and 35,809 higher
incidences total 36,529 representatives. With the initial packet this
gives 669,050 representatives in 105 orders.

| Part | Quantity | SHA256 |
|---|---:|---|
| Upper generated C++ | 4,587 groups | `a53d9a9250ff5794a8bd9c37f0a99598bc6e3f686325b17d6593c1bee6c54a0a` |
| Upper accepted rows | 8,775 leaves | `1ca4e5ab5996f35394daeca81b48b98cca7e3ba6cdb9e1346ddb336cdb3094a4` |
| Lower generated C++ | 710 groups | `35cbe10e26c964d62e5b307c0ec2f490519cacd66aededc3fd06a8ee762f5ad2` |
| Lower ordered summaries | 9,307 leaves | `b107b9f9dfb8a13e75e026a3a3e3be3b84f284e769d591284062be763d291642` |

The upper calculation ended at interval width 1/128. The lower accepted
leaf counts in ascending order were 994, 982, 968, 953, 945, 924, 897,
884, 886, 874. The smallest certified low margin for 1-S_test in
millionths is 796. This is a sufficient inequality in the proof, with
no implication of a spectral margin of this size.

The limiting issue below this range is quantitative. At decreasing h
the angular good-draw estimate must absorb the same Fourier and phase
errors with a larger factor 2 tan(pi/h). Meanwhile the short-suffix
argument needs a first radial floor at the preceding cut. A promising
next step is to bound the omitted moment conditionally on the amount of
leakage before paying the full resolvent loss. The full-prefix improvement
is its zero-leakage endpoint.
