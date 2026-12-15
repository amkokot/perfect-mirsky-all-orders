# A single prefix argument for orders 160 through 449

**Research result for independent verification, 14 December 2026.** This is a replacement for the middle and upper finite blocks in the [composition](https://github.com/amkokot/perfect-mirsky-hjl/blob/cdae740070f426c0f327ec5393c684365fa60085/notes/winner-prices/COMPOSITION.txt). It assumes the analytic prefix estimates specified below. It uses no inclusion theorem at any other order, no imported sector table and no 450 splice.

**Claim.** For every integer $160\le n\le449$, the eigenvalue set of real doubly stochastic matrices of order $n$ is the union of the filled regular root polygons through $n$.

The proof has one running quantity. Sort the eigenvector by decreasing modulus. At each cut, either the permutation usually keeps the two parts separate, so its angular motion has to wind an integer number of times, or mass often crosses the cut, so the two radii at the cut have to be close. The same loss pays for both. The first alternative becomes impossible at the last cut, where crossing is impossible. The role of the computation is to ensure the radii stay high enough for this argument to reach the last cut.

## 1. Reduce the orders before doing analysis

Use the elementary first chord, real segment, root rays and reverse inclusion by a mixture of powers of a cycle as in [PROOF](PROOF.txt). In every other sector, reflect as needed and write

$$
\alpha=\arg(\lambda)/(2\pi)=p/d+t/(de),\qquad
pe\equiv-1\pmod d,\quad 0<t<1,\quad 2\le d<e\le n<d+e.
$$

Here $d,e$ are coprime. Fix $d,e$ and $M=d\lfloor n/d\rfloor$. The eligible orders form the single integer interval

$$
[\max(160,e,M),\ \min(449,d+e-1,M+d-1)].
$$

Call the right endpoint $N$. Pad a hypothetical counterexample by fixed states to $N$, with zero eigenvector entries. Their hull already contains zero since the column sums center the marks. Outside the union at the **original** order we have the two radial bounds from $\Pi_M,\Pi_e$ throughout. A test at rank $h$ can use $\Pi_h$ because it first has a positive floor at that rank. Forcing a positive radius beyond the original dimension is itself a contradiction. This proves transfer for this algorithm even when a short tail includes padded zeros. No implication from equality at $N$ alone is used.

The resulting 91,469 intervals cover 4,408,592 noninitial incidences. The reader constructs them twice, by interval endpoints and independently at each original order. There are also 290 first chords.

## 2. One state and two ways to move it

Write $a_i=|v_i|$ with $1=a_1\ge\cdots$, $Av=\lambda v$, $r=|\lambda|$. On a closed angle panel take $E\ge1-r$ from the two radial bounds. Let $A$ be the average of permutations $P$. On the first $h$ rows use

$$
L=\sum a_i,\quad Q=\sum 1/a_i,\quad \mu=L/h,\quad
U_h=\sum ((Aa)_i-ra_i),\quad w_h=U_h/(E\mu).
$$

All summands of $U_h$ are nonnegative by the triangle inequality. If $g_h=a_h-a_{h+1}$, $C_h$ is expected exit count and $P_h$ is preservation probability, cancellation of arrivals gives

$$
0\le w_h\le h,\qquad g_h(1-P_h)\le g_h C_h\le E\mu(h-w_h).
$$

Thus $w_h$ increases weakly. This is the only angular state we propagate.

* **Start.** Use the two estimates for the minimum support $H$ and the vertex count $s=\lceil\pi/\tau\rceil$ of PROOF §1. At $d\ge16$ also use [UPPER](UPPER.txt) §1 for the count. The first $s$ radii are at least $H$. If any hull vertex is still missing at $h$, then $a_{h+1}\ge H$.
* **At each rank.** Use either PROOF §4 with the corrected reciprocal tilt $t_i=t/(Qa_i)$ or the physical test below. A passing test excludes full height and otherwise caps $g_h$. Keep both caps when both apply. In the tilt search only a successful strict inequality is used. Closed panels may touch a root ray because the estimates are needed only at interior angles.
* **Improve the cap.** For $d\ge16$ use UPPER §3. Preservation at two nearby cuts traps a singleton or pair. Centering the permutation error bounds the probability of that event. At $d<16$ use PROOF §§3–5. Stop the walk at its first exit or the $d$-step return. Unless the next radius is already at least $H$, the angular gaps of the prefix refine those of the hull and the stopped bound applies. Also use the short-tail spectral cost when $N-h<d$.
* **Finish.** Failure to find either rank test rejects the panel. Success propagates a new floor at every proper cut. At $h=N$ the same test leads to contradiction.

The high and low rules are choices of estimates inside the same induction. The low rule uses bins for $w_h$, the high rule needs no bins.

## 3. A single physical estimate with no population hypothesis

Use the notation of [PREFIX](PREFIX.txt). Put $m=a_h$, $u=\operatorname{mean} a_i$, $S=\operatorname{mean} a_i^2$, $V=1/S$, $Z=S\operatorname{mean} a_i^{-2}$, $D=u-1/\operatorname{mean}(1/a_i)$. A physical row asserts that exteriority forces

$$
h<N,\qquad h(a_h^2-a_{h+1}^2)<S[11+15(Z-1)].
$$

Here is a common proof of the bad-draw bound for **all** rows. It removes the 470 subintervals in PREFIX §B, the separate .09 estimate in UPPER and the need for a population assumption in this lemma. The code retains any stronger entry checks, which only restrict use.

Assume full height or the reverse squared-gap inequality. In PREFIX §B the expected slack is at most $9.89D/(2h)$. Put $x=\sqrt{D/u}$. The pair expansion gives $4x^2\le Z-1\le .08$. Averaging $a+m/a\le1+m$ and using AM–GM gives

$$
u\operatorname{mean}(1/a_i)\le (1+m)^2/(4m),
\qquad m\le(1-x)/(1+x).
$$

Since $V\le1.21$ and $u\le\sqrt S$, we have $S/(m u)\ge10/(11m)$, where the denominator is the product of $m$ and $u$. The ratio of the slack to the leaking loss is at most

$$
\frac{9.89x^2}{(11+60x^2)\frac{10}{11}\frac{1+x}{1-x}-9.87}<.05.
$$

Indeed after multiplication by $1-x$ the denominator minus $197.8x^2$ is at least $.13+19.87x-144x^2$, positive by concavity at both ends of $[0,.142]$. For a preserving bad draw the ratio is at most

$$
\frac{9.89\cdot .02}{120(1-\cos(.75))-\pi^2}<.05
$$

since $hm\ge60$, the optimizing displacement is below .053 and the tolerance is at least .81. The single expected slack pays the smaller loss, so the total bad probability is below .05.

Use PREFIX §§C–E with this bound. The common rational verifier [scalar1280.py](scalar1280.py) tests the two tables at $n=160$ and each row's minimum height, using the monotonicities in §E. The low table uses both spectral classes, the other only the nonwestern class. It checks all 30 combinations, including the small-height tolerances of UPPER. In §D keep $b\le G(x_{\rm loss}-\Gamma)$ with $x_{\rm loss}=1-r^2$ and $\Gamma$ the leakage loss. The factor four from squaring the mean estimate cancels the quarter from $\Gamma(x_{\rm loss}-\Gamma)\le x_{\rm loss}^2/4$. The scalar margins in millionths for absorption, nonleakage and leakage are at least 26506, 25374 and 220461.

## 4. What the checker optimizes

For floors $l_i\le a_i\le1$, any $b_i\in[l_i,1]$ satisfies

$$
(\sum b_i)(\sum 1/b_i)
\le h^2+h\sum (l_i+1/l_i-2).
$$

Expand about 1, discard the nonpositive cross term and use monotonicity. Apply also to squared radii with squared floors rounded down. These sums need only a running update. At large denominators try this cheap bound first. If necessary restart the panel with the suffix maximum in PROOF §5. Small denominators use the suffix maximum directly.

At small denominators place $w_h$ in bin $\lfloor B w_h/N\rfloor$ at proper cuts. The bin bounds are rounded outwards and truncated at $h$. Use 384 bins at $d=2$, 192 at $3\le d\le5$ and 96 otherwise. For any one panel the bin indices never decrease. Thus maximization over previous states is a prefix maximum. Entries beyond the current cut's range are unused. At $d\le7$ also use windows of up to $d$ cuts at prices $k/N$ for $0\le k\le9$ as in PROOF §5. Otherwise one cut at price zero suffices. To see the induction, subtract the price times the probability of preservation at each cut, bound the sum of those probabilities once for the window, then minimize over prices and windows. Each local price bound is nonnegative, so a reset to $H$ inside a window can only improve the bound. The stop angles range from approximately $3/h$ through $12/h$ at increments of about $.5/h$. These are free choices in the inequalities. Every actual angle used lies in $(0,\pi/2)$.

## 5. Reproduction and limits

Keep the three files [compact1280.cpp](compact1280.cpp), [scalar1280.py](scalar1280.py) and [replay1280.py](replay1280.py) together. With Python 3.10+ and g++ on PATH run

    python3 -I -S -B replay1280.py

The driver checks the scalar guards and roster, compiles with assertions and undefined-behavior checks, then tests both halves whenever a panel does not pass. All numerical acceptance uses directed integer arithmetic. The square-root seed is corrected by integer comparisons. Only denominator two needed refinement. The driver restarts each rejected representative in full with 1024 bins there. Both passes have dyadic depth at most eleven.

The 24 original shards gave 91,467 first-pass successes and 192,601 successful panel visits including partial work on the two rejected representatives. The only refinements were $(N,d,e)=(161,2,161),(163,2,163)$. The same kernel with the single bin-count substitution passed both from scratch in 57 and 56 leaves. The roster, source hashes and every shard input digest were checked. The packaged serial driver was tested on the roster and representative regular and refined calls. The full computation used the sharded driver. No archived solver outputs are inputs.

This argument imports the mathematical estimates in PROOF §§1–5, PREFIX and UPPER §§1,3 at [32f9b506](https://github.com/amkokot/perfect-mirsky-hjl/tree/32f9b506b534d22be28de7f23408995024ceec11/notes/stopped-angular-cuts). Use the corrected reciprocal tilt there. Their original order ranges constrain their old runs. The inequalities used above are uniform under the checked local hypotheses. The new calculation substitutes for the old computations at 160–449 only. It still needs independent mathematical and implementation review.
