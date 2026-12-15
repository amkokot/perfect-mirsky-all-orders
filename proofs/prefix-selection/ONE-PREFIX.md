# One prefix proof for the finite range

Private research proof for checking. The two mathematical parts are this note and [the chord comparison](CHORD-COMPARISON.md). The latter is the only substantial local spectral input. The [earlier composition](https://github.com/amkokot/perfect-mirsky-hjl/blob/cdae740070f426c0f327ec5393c684365fa60085/notes/winner-prices/COMPOSITION.txt) explains the larger project. Here the calculation starts from the original hypotheses, without using any of the earlier finite-order certificates.

**Result and replay.** For every $64\le n\le449$, the eigenvalue set of real doubly stochastic matrices of order $n$ equals the union of the filled root polygons through $n$. This is a computer-assisted proof candidate subject to independent review. It replaces the entries from 70 through 449 in the earlier map and the upper part of its 60–69 entry. It does not settle any additional order beyond that map or assert unrestricted HJL.

Run `python3 -I -S -B replay1300.py` with [the driver](replay1300.py), [the integer kernel](prefix1300.cpp) and [the scalar check](guard1300.py) together, with g++ on PATH. The 98,804 interval representatives cover 4,602,722 noninitial incidences at 64–449. The first chords are elementary.

The actual replay used 24 one-core shards with `--explore` coverage, starting at 40. All 24 shard rosters and their digests were checked. Of 99,631 groups, 157 were unresolved and all ended below 64. There were 178,599 successful leaf visits, including partial work on groups eventually left unresolved, and 47,331 of those visits used the more detailed calculation. At 40–63 the partial coverage is 9,515 of 10,018 noninitial incidences. Use the same command with `--explore` to print the exact unresolved triples and multiplicities. The separate serial driver checks both roster constructions. The original computation used the same kernel and a sharded launcher.

### How to read the proof

Sort the complex eigenvector entries by radius. At any cut, a permutation that crosses the cut loses radial mass. One that preserves it owes an integer turn. These compete for the same budget. If the two alternatives do not already force a small drop, line up the two adjacent roots of the prefix polygon and compare with their chord. The last cut has no crossing alternative, so one of these arguments must exclude it. The entire computation is a way of keeping a lower bound on the radii until we get there.

The running state is one increasing number. The optional improvements use other cuts of **the same random permutation**. No support classification, selected eigenvector theorem, convex contact hypothesis or numerical eigenvalue search enters this argument.

## 1. Start with one hypothetical witness

Write $Av=\lambda v$, $A=\mathbb E P$ a mixture of permutations, $(Pv)_i=v_{P(i)}$, $a_i=|v_i|$, $1=a_1\ge\dots\ge a_n$. Let $r=|\lambda|$, $\theta=2\pi\alpha=\arg\lambda$. Let $U_n$ be the union of the filled regular root polygons $\Pi_j$ through order $n$.

The reverse inclusion follows by mixing powers of a cycle on its first Fourier mode and padding by fixed points. Suppose $\lambda\notin U_n$. The numerical range of each permutation lies in the convex hull of all these roots by unitary diagonalization. So does $\lambda$ by taking a Rayleigh quotient. This gives $r<1$, excludes the first chord sector and its reflection, and handles root rays. Real points are covered by $[-1,1]$.

By elementary Farey adjacency and conjugation, write
$$
\alpha=p/d+t/(de),\quad 0<t<1,\quad pe\equiv -1\pmod d,\quad
2\le d<e\le n<d+e,\quad (d,e)=1.
$$
Fix $d,e,M=d\lfloor n/d\rfloor$. The orders with this triple form one interval, from $\max(M,e)$ to $N=\min(d+e-1,M+d-1,449)$, truncated to the requested range. Pad an exterior witness to $N$ with zero entries and fixed points. The mark hull already contains zero by centering. The two original polygons $\Pi_M,\Pi_e$ remain available throughout. We invoke $\Pi_h$ only after proving $a_h>0$, so $h$ cannot exceed the original order. This justifies the grouping even when $n<N$. Below use $N$ for the padded order (called n in the checker).

On a closed panel $t_0\le t\le t_1$ set
$$
f=\frac{2\pi^2(de-Mt_0)}{d^2e^2M\cos(\pi/M)},\quad
g=\frac{2\pi^2(d-1+t_1)}{d^2e^2\cos(\pi/e)},\quad
E=\min(t_1 f,(1-t_0)g).
$$
Use upper bounds throughout. Indeed the radial deficit at fractional edge position $u$ on $\Pi_k$ is at most $2\pi^2u(1-u)/(k^2\cos(\pi/k))$ by subtracting cosines. Use $u=Mt/(de)$ and $(1-t)/d$. Thus $1-r\le E$, $(1-r)/t\le f$, and we may tighten $f$ by $E/t_0$ when $t_0>0$.

## 2. A starting floor

The mark hull $K$ contains zero in its interior by centering and nonreality and contains $\lambda K$. Put $\delta=2\pi t/e$. Let $\tau$ bound $(r^{-d}-\cos\delta)/\sin\delta$. Use
$$
\tau=\frac{df/((1-dE)(2\pi/e))+\delta_{\max}/2}{1-\delta_{\max}^2/6}
$$
by Bernoulli and Taylor. On each edge the log radial function has derivative $\tan(\phi-\text{normal angle})\ge-\tau$, by testing the rotated point against the edge. Its second derivative is at least one. Integration around the polygon thus bounds the sum of squares of half-gaps in vertex angle by $\pi\tau$. The count is at least $\pi/\arctan\tau$. Indeed a gap $w$ contributes at least $\log\cos\eta-\log\cos(w-\eta)$ to the increment, with $\eta=\arctan\tau$, so convexity gives this count. Use $\tau-\tau^3/4$ as an upper bound on the arctangent for $\tau<.5$, otherwise $\tau$. For $d\ge8$ we may improve both bounds using the reverse return at $e-d$ steps through angle $\psi=2\pi(t/e+(1-t)/d)$. Apply the same proof after reflection, using
$$
\frac{(e-d)E/(1-(e-d)E)+\psi_{\max}^2/2}
{\psi_{\min}(1-\psi_{\max}^2/6)}.
$$

Before taking that improvement, every vertex has radius at least
$$
H=1-(d-1)E-\max\{N\tau^2/(2d),\delta_{\max}^2/2\}.
$$
Here are details. The periodic log support function has derivative at least $-\tau$ by the same rotation test on a supporting vertex (take the test direction fixed). On a vertex cone its second derivative is at most $-1$. Its negative variation is at most $\tau^2/2$ per cone, by integrating backward from the final derivative. Thus total negative variation is at most $N\tau^2/2$. Start at a mark of modulus one. Among its first $d$ orbit directions the spacings differ by at most $\delta$, since they displace a regular grid by $j\delta/d$ and neighboring indices in angular order differ by one fixed residue modulo $d$. For direction $\beta$ let $l\theta$ be the preceding orbit direction with forward distance $s$. If $s\le\delta$ or $s$ exceeds the smallest spacing, project a point within $\delta$. Otherwise take disjoint forward arcs starting at $j\theta$ of lengths $s$ for $j\le l$ and $s-\delta$ for $j>l$. Support starts at least $r^j$. Transport the endpoint to $\beta$ by $l-j$ or $l-j+d$ powers, respectively. Sum logarithms. The total exponent is $d(d-1)$ and the arcs cost at most the negative variation. This gives the stated bound in all directions by $e^{-x}\ge1-x$.

Start with that many entries at height at least $H$, using the improved count. If some vertex still lies beyond a later cut $h$, then $a_{h+1}\ge H$ and the running deficit may restart at zero.

## 3. Price an angular mismatch

Use $L=\sum_{i\le h}a_i$, $Q=\sum_{i\le h}1/a_i$, $\mu=L/h$ and phases $\phi_i$. Zeros may be assigned arbitrary phases. Put
$$
u_i=\mathbb E a_{P(i)}(1-\cos(\phi_{P(i)}-\phi_i-\theta))=(Aa)_i-ra_i,
\quad U_h=\sum_{i\le h}u_i,\quad w_h=U_h/(E\mu).
$$
The expected missing minus incoming radius $R_h=(1-r)L-U_h$ is nonnegative. At a proper cut let $g_h=a_h-a_{h+1}$, $p_h$ be break probability and $C_h$ the expected exit count. Then
$$
g_h p_h\le g_h C_h\le R_h\le E\mu(h-w_h),\qquad 0\le w_h\le h.
$$
The $w_h$ increase weakly since $U_h$ increases and $\mu$ decreases. Breaking is impossible at the end.

Tilt the mismatches by a signed total $x$ turns in proportions $1/(Q a_i)$. This choice can use the unknown witness. In units $2\pi^2/Q$, the expected angular cost plus $R_h$ is at most
$A+x^2$, $A=E LQ/(2\pi^2)$, by the row equations and $1-\cos u\le u^2/2$. For the angular part alone use $A w_h/h+x^2$.

On preservation, a block with signed sum $v$ of principal tilted mismatches in turns and reciprocal share $q$ pays at least
$$
2b v-(1+\epsilon)b^2 q,\qquad
\epsilon=B^2/(12(1-B^2)),\quad 2\pi|b|/(Q a_h)\le B\le .70.          \tag{1}
$$
Indeed apply the circular tangent of the chord comparison §5 at slopes $2\pi b/(Q a_{P(i)})$ and sum, for a block mapped to itself. For the entire prefix this gives $(1-\epsilon)v_0^2$ when the absolute sum is at least $v_0$, by taking $b=\pm v_0$.

Take $\nu$ a lower bound for $\operatorname{dist}(h\alpha,\mathbb Z)$ from the endpoints. No interior integral turn is possible by Farey adjacency. With $0\le x\le1/2-\nu$, tilt toward a half-turn, reducing the actual shift if necessary. Put $Y=(1-\epsilon)(\nu+x)^2$, using $B=\pi/(h a_h)$ or an upper bound. If $Y>A+x^2$, a full cut is impossible and $g_h\le Eh+2\pi^2 x^2/h$. Indeed a larger gap would pay more than the budget on each break too. We check the largest shift then bisect for a smaller one. In a state $w_0\le w_h\le w_1$ we may always use
$$
p_h\ge 1-(A w_1/h+x^2)/Y
$$
when $Y>0$, giving another gap cap whenever positive.

The alternative is the chord comparison. Use $x_{\rm loss}\le2E$, $d|1-\lambda|\ge 2\pi(1-E)(1-1/e)(1-\pi^2/(6d^2))$. For $d\ge3$ use $d|1-\lambda^2|\ge4(1-E)^2(1-2/e)$ by the distances of $\alpha,2\alpha$ from integers. For $d=2$ divide the bound $|1-\lambda^2|\ge(1-2E)\sin\delta$ by $2tf$ before canceling $t$. With prefix mean square $S$, the normalized parameters are $V=1/S$, $\rho^2=V a_h^2$, $Z=S\operatorname{mean}(1/a_i^2)$. Test every row up to the upper bound on $V$, multiplying the squared floor by the lower endpoint of that row's $V$ interval. The chord lemma excludes full rank and gives $a_h^2-a_{h+1}^2<K/h$ since $S\le1$. From a floor $l$ subtract at most $l-\sqrt{l^2-K/h}$ when the radical is positive. The full-prefix addition in §6 is used only at $N$.

## 4. Compare both integer windings at once

Here is the only backward step. At a difficult terminal cut $h$, suppose it is full or $g_h>G$, with $G=7/h$ rounded up (use 1 at $N$). Use the floors already proved. Orient the mismatch so its untilted sum modulo one is $v\in(0,1/2]$. At an earlier cut $i$ let $u$ be the corresponding oriented sum modulo one and $q=Q_i/Q_h$. Tilt the terminal prefix from $v$ to $t\in[.5,.9]$ as in §3. The expected price including the terminal radial debit is at most
$$
D=A+(t-v)^2 .
$$
On preservation at both cuts the terminal lifted sum is $t+j$ for an integer $j$. Subtracting $q$ times this sum from the tilted sum on the first block leaves
$$
u-q(v+j)\pmod1.
$$
**The tilt cancels.** Hence the absolute discrepancy is at least $d_j=\operatorname{dist}(u-q(v+j),\mathbb Z)$. Only $j=0,-1$ need separate treatment. Every other lift has absolute sum at least $2-t$.

Write $a=|t+j|$ and take $b\ge0$. Use slopes in (1) with common part $\pm a$ of the sign of the sum and corrections $\pm(1-q)b,\mp q b$ chosen to agree with the discrepancy. The two-block lower bound is
$$
(1-\epsilon)a^2 +2 b d_j -(1+\epsilon)b^2 q(1-q).                    \tag{2}
$$
This is also valid with $a$ reduced and the actual total retained in the discrepancy. The slopes need only satisfy $2\pi(a+\max(q,1-q)b)/(h a_h)\le .70$. No search for the signs is needed.

Let $C$ be the minimum of the bounds for $j=0,-1$, the bound at $2-t$ with $b=0$ (reduce the slope if necessary), and $hG/(2\pi^2)$. The last term covers terminal breaks via $R_h$. On other draws preserving $h$, the whole prefix always pays at least $B=(1-\epsilon)(1-t)^2$ from the one-block test. Thus whenever $C>\max(B,D)$,
$$
p_i\ge (C-D)/(C-B).
$$
All needed intervals follow from the panel and $i/(i+\sum_{k=i+1}^h1/l_k)\le q\le i/h$ for known floors $l_k$. The checker uses the maximum of $q(1-q)$ on this interval, endpoint intervals for the two affine discrepancies and a few allowed slopes. A panel crossing an orientation boundary may skip the test.

Rerun the forward argument up to $h$ with these earlier break floors. Retain the previous floors and unconditional gap caps. We can repeat using the improved floors under the **same** hypothesis. At most three passes are attempted. If a local test excludes full rank and gives gap cap $C'$ under the hypothesis, unconditionally the cut is proper and $g_h\le\max(G,C')$. If the rank is full there is no alternative. A failed trial certifies nothing. There is no nested appeal to this step.

## 5. Two forward estimates

**Stop at the first exit.** Suppose all vertices have appeared. The forward phase half-gaps $b_i$ at the prefix, including ties, sum to $\pi$ and have squared sum at most $\pi\tau$, since adding points subdivides gaps. Run the Markov chain from each prefix point, stopping at its first exit or step $d$, whichever comes first. If $S$ is the stopping time, $\lambda^{d-S}v_{X_S}$ has expectation $\lambda^d v_{X_0}$ by the row equation. The sum of expected moduli is at most $r^d L+dU_h$. Indeed the conditional drift in the modulus at step $j$ is $r^{d-j-1}u_{X_j}$, and the surviving occupation at each label is at most one by column sums. For the same reason the total exiting mass is at most $d C_h$.

Take a trial $0<s<\pi/2$, $c_i=\min(b_i,s)$. In the initial mark's frame use the functional $\Re+\tan(c_i)\Im$. A surviving endpoint scores at most its modulus, since it avoids the open arc $(0,2c_i)$. An exiting one has modulus at most $1-g_h$ and costs at most an additional factor $A_s=\sec s-1$. Thus
$$
U_h+(1-g_h)A_s C_h\ge
r^d[\sin\delta\sum a_i c_i-(1-\cos\delta)L]/d.
$$
If $b$ lower bounds the right side divided by $\mu$, $B=E(h-w_0)$ and $b>E w_1$, then $g_h\le A_s B/(b-E w_1+A_s B)$.

For an explicit bound put $v=\pi\tau-\pi^2/h$, $m=\operatorname{mean}l_i$, $T\ge LQ$. Then
$$
\sum a_i c_i/\mu \ge \pi-
\frac{\pi-hs+\sqrt{(\pi-hs)^2+h v}}2-
\sqrt{h v(T/h^2-1)/m}.
$$
The first debit bounds $\sum(b_i-s)_+$ by Cauchy. Truncation does not increase variance. Apply centered Cauchy to the truncated gaps, using
$\operatorname{Var}(a)\le \operatorname{mean}((a-h/Q)^2/a)=\mu-h/Q\le\mu(T/h^2-1)$.
A positive gain uses $r^d\ge1-dE$. If a vertex is missing, simply restart at $H$.

**Charge adjacent breaks together.** This optional step is used only on sufficiently fine panels at $N\le90$. For one permutation let $x_i=g_i 1_{\{i\text{ breaks}\}}$ on any consecutive window of cuts, zero elsewhere, and let $r_i$ be the missing minus incoming radius at cut $i$. Then
$$
\sum g_i r_i\ge\sum x_i^2+\sum x_i x_{i+1}
=\tfrac12\sum(x_i+x_{i+1})^2.
$$
Indeed when adjacent cuts both break a jump must skip the middle label in at least one direction. If no jump does, a crossing of the first cut uses that label on both sides and the second cannot break. A skip increases the incoming deficit at the first cut or the missing surplus at the second, giving the same product. The two possible extras at one cut are on opposite sides and add. Include both zero endpoints of the window.

Use the tangent $y^2/2\ge My-M^2/2$ and take expectations. With $k$ cuts this gives
$$
\sum g_i\le(k+1)M/2+\sum g_i(1+R_i/M-2p_i).                       \tag{3}
$$
Use a cap on each gap times the positive part of its coefficient. On a restart set earlier gaps through the last restart to zero for this estimate, which is valid on the remaining subwindow. Thus a cap using the stopped estimate need only hold after that restart.

## 6. The actual induction

For each rank maintain a common floor $l_h$ and upper bounds on $(H-a_h)_+$ by bin of $w_{h-1}$. On proper cuts take bin $\lfloor B w_h/N\rfloor$ with $B=256$ at $d=2$, 128 at $3\le d\le10$ and 64 otherwise. Bin endpoints are rounded out and truncated to $[0,h]$. Because $w_h$ increases weakly, the incoming bound in each bin is the prefix maximum of the old array, limited also by $H-l_h$. Add the smallest gap cap available there. For (3), for each trial $M$ carry another array. Start a window with the incoming bound plus $M/2$ or extend via the preceding prefix maximum for this $M$, whichever is smaller. Add the positive-part price and $M/2$. Minimize the resulting upper bounds. This is valid for each actual path, with no assertion that the maximizing bins come from any eigenvector. The common next floor is $H$ less the worst bound, clipped from above at the previous floor. A coarser first pass simply subtracts the unconditional gap cap.

For the reciprocal moments, the maximum of $(\sum b_i)(\sum 1/b_i)$ under sorted floors $l_i\le b_i\le1$ occurs at ones followed by floors. At fixed sum fill the first coordinates first. This majorizes every feasible vector, hence maximizes the reciprocal sum. The one possible intermediate coordinate gives a convex product as it varies between endpoints. Apply also to squared radii, rounding squared floors down. The cheap initial pass expands about 1 and drops a nonpositive cross term, giving the bound $h^2+h\sum(l_i+1/l_i-2)$.

The integer checker uses scale $10^{12}$, directed quotients with 128-bit intermediates and integer corrections to square roots. The rational check brackets $\pi$ by the alternating Machin series. All runs require assertions and undefined-behavior checks. A successful leaf covers a whole closed panel subject to the open Farey endpoints, and each split must succeed on both halves. A failed leaf means that the inequalities were inconclusive there. No saved solution table is required.
