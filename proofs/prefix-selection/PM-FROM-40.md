# Perfect–Mirsky from order 40

**Theorem under review.** Let $\mathcal D_n$ be the set of real doubly stochastic matrices of order $n$ and $\Pi_j$ the filled convex hull of the $j$th roots of unity. The following is a computer-assisted proof candidate for
$$
\bigcup_{A\in\mathcal D_n}\sigma(A)=U_n:=\bigcup_{j\le n}\Pi_j,\qquad n\ge40 .
$$

This research draft is self-contained apart from standard elementary results and the four verification files below. The lower orders, including the exception at five, require separate arguments. The proof makes no claim about HJL. No earlier order certificate or large-order result is an input.

### Why one local estimate suffices

Sort one eigenvector by modulus. Cut it after its first $h$ coordinates. A permutation either crosses the cut or preserves it. A crossing loses at least the radial gap. On preservation the product of those coordinates is unchanged, so their phase errors add up to a prescribed number of turns modulo an integer. **The two costs come out of the same budget.** Whenever both alternatives are expensive, the gap must be small.

The hard situation is a nearly integral turn. Here we compare the permutation draws in pairs after rotating each back by its own neighboring root. Their phase logarithms sum to zero. A complex variance identity then lets us compare with the chord of $\Pi_h$ while keeping the original eigenvector fixed. The resulting bound is on the drop in **squared** radius. When the hypotheses hold at the last cut, they rule it out because crossing is impossible.

Thus it suffices to start with a sufficiently long prefix of large radii and control the total drop until the last coordinate. Everything after the local comparison is a way of summing this drop. There is no search over supports, permutations, or candidate eigenvectors.

| Part | Purpose | Where used |
|---|---|---|
| A | Cut identities and geometry, then a finite propagation rule | A1–A3 throughout, A4–A6 at 40–449 |
| B | One local chord comparison, including the last cut | All three ranges |
| C | Sum over integer coordinates of the cut and nearest winding | $n\ge450$, smaller Farey denominator $d\ge60$ |
| D | Spread each cut over an interval and charge short invariant blocks | $n\ge450$, $2\le d\le59$ |

The common step is the boxed inequality (W) in A3. Weighting earlier rows gives the finite backward estimate. Using a difference of two minimum costs gives both infinite-range estimates. For a first reading, take B1 as a lemma. Its proof uses B2–B3 for the variance argument and B4–B5 for the two scalar estimates. The letters $p,q,r$ are local to each part. In particular $r$ in C is an upper bound on the scaled rank. Read A1–A3 and C for a hand proof of an infinite range. The finite and bounded-denominator arguments can then be checked separately. Equation numbers are local to each part.

### Verification

Run `python3 -I -S -B replay1376.py` with g++ on PATH. The optional `--setup` checks the scalar guards, both builds, the scaled calculation, the roster and three finite samples only. The inputs are [the driver](replay1376.py), [the scalar inequalities](guard1376.py), [the finite kernel](prefix1376.cpp), and [the scaled kernel](scaled1321.cpp). The driver checks the two kernel hashes, compiles with assertions and undefined-behavior checks, compares two independent enumerations of the finite roster, and rejects any unresolved group in the theorem. Part C uses only hand inequalities after B.

The finite run used 24 one-core shards. We checked the membership, count and input hash of each. **99,631 groups cover 4,612,740 noninitial incidences**, with 174,731 successful panels and 45,543 requiring the finer pass. Part D passed **615 panels** for infinitely many orders. These orders already had project proofs. The reduction here is to one common proof with four small source files. No previous checker is needed. The [small-order optimization](JOINT-GRID.md) is a separate proposal and is not an input.

# A. Paying for radial gaps

## A1. Start with one hypothetical witness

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

## A2. A starting floor

The mark hull $K$ contains zero in its interior by centering and nonreality and contains $\lambda K$. Put $\delta=2\pi t/e$. Let $\tau$ bound $(r^{-d}-\cos\delta)/\sin\delta$. Use
$$
\tau=\frac{df/((1-dE)(2\pi/e))+\delta_{\max}/2}{1-\delta_{\max}^2/6}
$$
by Bernoulli and Taylor. On each edge the log radial function has derivative $\tan(\phi-\text{normal angle})\ge-\tau$, by testing the rotated point against the edge. Its second derivative is at least one. Integration around the polygon thus bounds the sum of squares of half-gaps in vertex angle by $\pi\tau$. The count is at least $\pi/\arctan\tau$. Indeed a gap $w$ contributes at least $\log\cos\eta-\log\cos(w-\eta)$ to the increment, with $\eta=\arctan\tau$, so convexity gives this count. Use $\tau-\tau^3/4$ as an upper bound on the arctangent for $\tau<.5$, otherwise $\tau$. For $d\ge8$ we may improve both bounds using the reverse return at $e-d$ steps through angle $\psi=2\pi(t/e+(1-t)/d)$. Apply the same proof after reflection, using
$$
\frac{(e-d)E/(1-(e-d)E)+\psi_{\max}^2/2}
{\psi_{\min}(1-\psi_{\max}^2/6)}.
$$

Write $k$ for any upper bound on the number of vertices, initially $N$. After taking the better derivative bound $\tau$, every vertex has radius at least
$$
H=1-(d-1)E-\max\{k\tau^2/(2d),\delta_{\max}^2/2\}.
$$
Here are details. Write $\tau_0$ for the forward bound alone. The periodic log support function has derivative at least $-\tau_0$ by the same rotation test on a supporting vertex (take the test direction fixed). On a vertex cone its second derivative is at most $-1$. Its negative variation is at most $\tau_0^2/2$ per cone, by integrating backward from the final derivative. The reflected return bounds positive variation in the same way. On a period the two variations agree, so total negative variation is at most $k\tau^2/2$ with the better bound. Start at a mark of modulus one. Among its first $d$ orbit directions the spacings differ by at most $\delta$, since they displace a regular grid by $j\delta/d$ and neighboring indices in angular order differ by one fixed residue modulo $d$. For direction $\beta$ let $l\theta$ be the preceding orbit direction with forward distance $s$. If $s\le\delta$ or $s$ exceeds the smallest spacing, project a point within $\delta$. Otherwise take disjoint forward arcs starting at $j\theta$ of lengths $s$ for $j\le l$ and $s-\delta$ for $j>l$. Support starts at least $r^j$. Transport the endpoint to $\beta$ by $l-j$ or $l-j+d$ powers, respectively. Sum logarithms. The total exponent is $d(d-1)$ and the arcs cost at most the negative variation. This gives the stated bound in all directions by $e^{-x}\ge1-x$.

**Near the minimum vertex count.** There is another bound which becomes stronger when few vertices are available. Let $k$ be an upper bound on their count and let $\tau_0$ be the forward derivative bound before the reverse improvement. One may also take
$$
H=1-(d-1)E-\max\left\{\tau_0\delta_{\max},
  \frac{\tau_0\sqrt{\pi(k\tau_0-\pi)}}{d}+\frac{\tau_0^2}{2}\right\}.
$$
Indeed, the log radial increment on a whole vertex gap of width $2b_i$ is at least $2b_i(b_i-\tau_0)$ by integrating its derivative. Let $c_i=\tau_0-b_i$ and $a=\sum b_i c_i\ge0$. The sum of the negative parts of the whole-edge increments is at most
$$
2\sum b_i(c_i)_+
\le a+\sqrt{(\pi\tau_0-a)(\tau_0(k\tau_0-\pi)-a)}
\le\tau_0\sqrt{\pi(k\tau_0-\pi)}
$$
by Cauchy twice. A suffix of an edge costs at most its whole negative increment by convexity. A terminal partial edge costs at most $\tau_0^2/2$ by the derivative bound and curvature. Thus on $d$ disjoint forward arcs we need only add $d\tau_0^2/2$ to the whole-edge estimate.

Apply the same orbit transport as above, this time to radial lengths. For $s\le\delta$ the derivative bound alone gives the first term. Otherwise the arcs are disjoint even if $s$ exceeds the smallest spacing. Indeed, the spacing after orbit label $j$ is $2\pi/d+c\delta/d$ or that value minus $\delta$, according as $j+c<d$ or $j+c\ge d$, where $pc\equiv1\bmod d$, $1\le c<d$. Spacings are nonincreasing in the label. The arcs of length $s$ for $j\le l$ and $s-\delta$ for $j>l$ therefore fit. This proves the second bound.

A simple strict improvement is available for $e=d+1$. Then $p=d-1$. After reflection the angle $\phi$ lies in $(2\pi/(d+1),2\pi/d)$. For $d\ge3$, exteriority to $\Pi_d$ gives $(r^{-1}-\cos\phi)/\sin\phi<\tan(\pi/d)$ by the first side of that polygon. The one-step count is at least $d+1$. For $d=2$ this follows from nonreality and centering.

Use the greater of the two lower bounds for $H$. Start with the lower count of vertices at that height. When needed, if the lower count is $s$, check the alternatives of exactly $s,s+1,s+2,s+3$ vertices and at least $s+4$, adjusting the initial count and $k$ accordingly. If some vertex still lies beyond a later cut $h$, then $a_{h+1}\ge H$ and the running deficit may restart at zero.

## A3. Price an angular mismatch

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

**One inequality for the cut and all earlier cuts.** Use nonincreasing weights $b_1\ge\cdots\ge b_h=1$. Write
$$
L_b=\sum_{j\le h}b_j a_j,\quad Q_b=\sum_{j\le h}1/(b_j a_j),\quad
D_i=E L_i-U_i,\quad L_i=\sum_{j\le i}a_j.
$$
Here $D_i$ is the available radial budget, including any slack in $E$. Tilt the mismatches by deterministic angles $\eta_j$. The weighted expected angular cost plus
$$
R_h+\sum_{i<h}(b_i-b_{i+1})D_i
$$
is at most $E L_b+\sum b_j a_j(1-\cos\eta_j)$. Indeed the expected sine term is zero and the cosine term has coefficient $ra_j$ by the row equation. For the untilted sum use summation by parts and $U_h+R_h=(1-r)L_h$.

Take a lower bound $\nu$ for $\operatorname{dist}(h\alpha,\mathbb Z)$ from the endpoints. No interior integral turn is possible by Farey adjacency. Take $0\le x\le1/2-\nu$ and tilt up to $x$ turns toward a half-turn, stopping there if reached earlier. On preservation the absolute sum of principal tilted mismatches is at least $\nu+x$ turns, since the total modulo one is fixed. Let $C_b(y)$ be the minimum cost with coefficients $b_j a_j$ for an absolute sum of at least $y$ turns. If $B=\pi/(Q_b a_h)\le.70$, then
$$
\boxed{\quad p_h g_h+(1-p_h) C_b(\nu+x)+\sum_{i<h}(b_i-b_{i+1})D_i
       \le E L_b+C_b(x).\quad}                                      \tag{W}
$$
At full rank put $p_h=g_h=0$. One uses the minimizing tilt on the right. The bound also holds with the actual tilt cost replacing $C_b(x)$ for any allocation with the same total shift.

Here is why a permutation of the arrivals cannot lower the minimizing cost on the left. For $c_j=b_ja_j$ use angles $\arcsin(k/c_j)$ with sum $2\pi y$, $0\le k\le2\pi y/Q_b$, $0\le y\le1/2$. Such $k$ exists by continuity. The corresponding tangents support $1-\cos$ through $\pi$ on the positive side by B5. Applied to absolute angles, these lines certify the minimum. For permuted coefficients $c'_j=b_j a_{P(j)}$ the same common slope $k$ works. The sum of the subtracted tangent intercepts is
$$
\sum_j \Phi(\log c'_j),\qquad
\Phi(t)=k\arcsin(k e^{-t})-e^t(1-\sqrt{1-k^2 e^{-2t}}).
$$
This is maximized at the original pairing. Indeed $\Phi'(t)=\sqrt{e^{2t}-k^2}-e^t$ is increasing, so swapping an inverted pair increases the sum by convexity. This proves (W) using the previous expected bound. For constant weights the coefficients merely permute and the rearrangement is unnecessary.

Two estimates suffice. Reciprocal allocation gives $C_b(y)\le2\pi^2 y^2/Q_b$. For $B\le.073$, differentiation gives $C_b'(y)=2\pi k\ge .999(4\pi^2)y/Q_b$, since $\sin u/u\ge1-.073^2/(6(1-.073^2))>.999$ at the minimizing angles. This **difference** bound will be used in C and D. The finite calculation uses a simpler absolute bound and reciprocal allocation throughout.

**The finite version.** Take all row weights one for the moment and use units $2\pi^2/Q$. On preservation, a block with signed sum $v$ of principal tilted mismatches in turns and reciprocal share $q$ pays at least
$$
2b v-(1+\epsilon)b^2 q,\qquad
\epsilon=B^2/(12(1-B^2)),\quad 2\pi|b|/(Q a_h)\le B\le .70.          \tag{1}
$$
Indeed apply the circular tangent in B5 at slopes $2\pi b/(Q a_{P(i)})$ and sum, for a block mapped to itself. For the entire prefix this gives $(1-\epsilon)v_0^2$ when the absolute sum is at least $v_0$, by taking $b=\pm v_0$.

For the reciprocal tilt $\eta_j=\pm 2\pi x/(Qa_j)$ the expected cost plus $R_h$ is at most $A+x^2$, $A=E LQ/(2\pi^2)$, and for angular cost alone it is at most $A w_h/h+x^2$. With $0\le x\le1/2-\nu$, tilt toward a half-turn, reducing the actual shift if necessary. Put $Y=(1-\epsilon)(\nu+x)^2$, using $B=\pi/(h a_h)$ or an upper bound. If $Y>A+x^2$, a full cut is impossible and $g_h\le Eh+2\pi^2 x^2/h$. Indeed a larger gap would pay more than the budget on each break too. We check the largest shift then bisect for a smaller one. In a state $w_0\le w_h\le w_1$ we may always use
$$
p_h\ge 1-(A w_1/h+x^2)/Y
$$
when $Y>0$, giving another gap cap whenever positive.

At a full prefix with a very small last radius we can use (1) without any tilt. If $a_h\ge l>0$ then $Qa_h\ge1+(h-1)l$. Take $b=\min(\nu,.69(1+(h-1)l)/(2\pi))$. The inequality $2b\nu>A+1.084 b^2$ excludes this case. This is used only for $hl<5$.

The alternative is the chord comparison. Use $x_{\rm loss}\le2E$, $d|1-\lambda|\ge 2\pi(1-E)(1-1/e)(1-\pi^2/(6d^2))$. For $d\ge3$ use $d|1-\lambda^2|\ge4(1-E)^2(1-2/e)$ by the distances of $\alpha,2\alpha$ from integers. For $d=2$ divide the bound $|1-\lambda^2|\ge(1-2E)\sin\delta$ by $2tf$ before canceling $t$. With prefix mean square $S$, the normalized parameters are $V=1/S$, $\rho^2=V a_h^2$, $Z=S\operatorname{mean}(1/a_i^2)$. Use B1 with these bounds, refining them as in A6. The chord lemma excludes full rank and gives $a_h^2-a_{h+1}^2<K/h$ since $S\le1$. From a floor $l$ subtract at most $l-\sqrt{l^2-K/h}$ when the radical is positive.

## A4. Compare both integer windings at once

Here is the only backward step. At a difficult terminal cut $h$, suppose it is full or $g_h>G$, with $G$ chosen from $j/(2h)$ for $j=14,13,\ldots,1$ and rounded up (use 1 at $N$). Use the floors already proved. Orient the mismatch so its untilted sum modulo one is $v\in(0,1/2]$. At an earlier cut $i$ let $u$ be the corresponding oriented sum modulo one and $q=Q_i/Q_h$. Tilt the terminal prefix from $v$ to $t\in[.025,.9]$ as in A3. The expected price including the terminal radial debit is at most
$$
D=A+(t-v)^2 .
$$
On preservation at both cuts the terminal lifted sum is $t+j$ for an integer $j$. Subtracting $q$ times this sum from the tilted sum on the first block leaves
$$
u-q(v+j)\pmod1.
$$
**The tilt cancels.** Hence the absolute discrepancy is at least $d_j=\operatorname{dist}(u-q(v+j),\mathbb Z)$. Only $j=0,-1$ need separate treatment. Every other lift has absolute sum at least $1+\min(t,1-t)$.

Write $a=|t+j|$ and take $b\ge0$. Use slopes in (1) with common part $\pm a$ of the sign of the sum and corrections $\pm(1-q)b,\mp q b$ chosen to agree with the discrepancy. The two-block lower bound is
$$
(1-\epsilon)a^2 +2 b d_j -(1+\epsilon)b^2 q(1-q).                    \tag{2}
$$
This is also valid with $a$ reduced and the actual total retained in the discrepancy. The slopes need only satisfy $2\pi(a+\max(q,1-q)b)/(h a_h)\le .70$. No search for the signs is needed.

Let $C$ be the minimum of the bounds for $j=0,-1$, the bound at $1+\min(t,1-t)$ with $b=0$ (reduce the slope if necessary), and $hG/(2\pi^2)$. The last term covers terminal breaks via $R_h$. On other draws preserving $h$, the whole prefix always pays at least $B=(1-\epsilon)\min(t,1-t)^2$ from the one-block test. Thus whenever $C>\max(B,D)$,
$$
p_i\ge (C-D)/(C-B).
$$
All needed intervals follow from the panel and $i/(i+\sum_{k=i+1}^h1/l_k)\le q\le i/h$ for known floors $l_k$. The checker uses the maximum of $q(1-q)$ on this interval, endpoint intervals for the two affine discrepancies and a few allowed slopes. A panel crossing an orientation boundary may skip the test. The tilts below a half-turn matter for small gap thresholds, where a half-turn can itself cost more than the radial charge on a break.

**One additional budget bound.** In (W) take $b_j=b>1$ through the earlier cut $i$ and one thereafter. Take $x=1/2-\nu$ and $Q_{\min}=i/b+h-i\le Q_b$. Use this test only for $B=\pi/(Q_{\min} l_h)\le.70$ and $GQ_{\min}\ge\pi^2/2$. A break at $h$ pays at least $G$ under the hypothesis. On preservation, (1) with coefficients $b_j a_j$ gives $C_b(1/2)\ge 2\pi^2(1-\epsilon)/(4Q_b)$. Thus
$$
D_i\le\frac{E L_b-D_b'/Q_b}{b-1},\qquad
D_b'=2\pi^2\big[(1-\epsilon)/4-(1/2-\nu)^2\big]_+ .
$$
For zero positive part this follows simply from $D_i\le E L_i$.

Maximize the right side over the known floors by the filling rule of A6. At fixed sum fill $b_j a_j$ up to $b_j$ from the left, starting at $b_j l_j$. Each partial sum is maximal since all later floors are compulsory. The one intermediate variable $x$ occurs through a linear term and $-D_b'/(c+1/x)$ with $c\ge0$, a convex function of $x$. Thus only ones followed by floors in the original radii need be tried. Take the smallest upper bound over $b$ in $1.05,1.1,1.2,1.4,1.7,2,3,5$. In a bin for $w_i$ this caps the available amount $E\mu_i(i-w_i)$, so an inconsistent bin may be dropped and the gap cap from $p_i$ may be sharpened.

Rerun the forward argument up to $h$ with these earlier break floors. Retain the previous floors and unconditional gap caps. We can repeat using the improved floors under the **same** hypothesis. At most three passes are attempted per threshold. If a local test excludes full rank and gives gap cap $C'$ under the hypothesis, unconditionally the cut is proper and $g_h\le\max(G,C')$. If the original and conditional radius floors at $h$ are $z,z'$ then $a_{h+1}\ge\min(z-G,z'-C')$. This keeps the better radius together with the corresponding gap. If the rank is full there is no alternative. A failed trial certifies nothing. There is no nested appeal to this step. The finite checker tries it on difficult panels and also at a proper cut $h=e$ with gap cap above $.05$. For $d\le10$ it keeps just the first threshold. The trial tilts start at $.025$ with step $.025$ there, $.010$ otherwise, through $.9$. Skipping any trial only weakens the estimate.

## A5. Two forward estimates

**Stop at the first exit.** Suppose all vertices have appeared. The forward phase half-gaps $b_i$ at the prefix, including ties, sum to $\pi$ and have squared sum at most $\pi\tau$, since adding points subdivides gaps. Run the Markov chain with transition matrix $A$ from each prefix point, stopping at its first exit or step $d$, whichever comes first. If $S$ is the stopping time, $\lambda^{d-S}v_{X_S}$ has expectation $\lambda^d v_{X_0}$ by the row equation. The sum of expected moduli is at most $r^d L+dU_h$. Indeed the conditional drift in the modulus at step $j$ is $r^{d-j-1}u_{X_j}$, and the surviving occupation at each label is at most one by column sums. For the same reason the total exiting mass is at most $d C_h$.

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

## A6. The actual induction

For each rank maintain a common floor $l_h$ and upper bounds on $(H-a_h)_+$ by bin of $w_{h-1}$. On proper cuts take bin $\lfloor B w_h/N\rfloor$ with $B=256$ for $N\le60$ or $d=2$, and otherwise 128 at $3\le d\le10$ and 64 otherwise. Bin endpoints are rounded out and truncated to $[0,h]$. Because $w_h$ increases weakly, the incoming bound in each bin is the prefix maximum of the old array, limited also by $H-l_h$. Add the smallest gap cap available there. For (3), for each trial $M$ carry another array. Start a window with the incoming bound plus $M/2$ or extend via the preceding prefix maximum for this $M$, whichever is smaller. Add the positive-part price and $M/2$. Minimize the resulting upper bounds. This is valid for each actual path, with no assertion that the maximizing bins come from any eigenvector. The common next floor is $H$ less the worst bound, improved by any direct next-radius estimate from A4 and clipped from above at the previous floor. A coarser first pass simply subtracts the unconditional gap cap.

For the reciprocal moments, the maximum of $(\sum b_i)(\sum 1/b_i)$ under sorted floors $l_i\le b_i\le1$ occurs at ones followed by floors. At fixed sum fill the first coordinates first. This majorizes every feasible vector, hence maximizes the reciprocal sum. The one possible intermediate coordinate gives a convex product as it varies between endpoints. Apply also to squared radii, rounding squared floors down. For the chord comparison keep the joint information. Between two successive endpoints of this filling rule, use the larger endpoint product to bound $Z$, the smaller total mass to bound $V$ from above and the larger mass to bound $h\rho^2$ from below. The cheap initial pass expands about 1 and drops a nonpositive cross term, giving the bound $h^2+h\sum(l_i+1/l_i-2)$.

The finite integer checker uses scale $10^{12}$, directed quotients with 128-bit intermediates and integer corrections to square roots. The rational check brackets $\pi$ by the alternating Machin series. All runs require assertions and undefined-behavior checks. A successful leaf covers a whole closed panel subject to the open Farey endpoints, and each split must succeed on both halves. The closed panels are split dyadically, to depth at most 12 at $N\le90$ and 9 otherwise. The vertex-count split may be used from depth 8 through order 90. A failed leaf means that the inequalities were inconclusive there. No saved solution table is required.

# B. The chord comparison

Rotate each good draw back by its own root and **keep the original eigenvector as the reference**. Two identities then do most of the work. The linear part of the logarithm has zero average after subtracting the remainder, because the product of the coordinates is unchanged. The complex second-moment error is exactly a square of the same difference as the real variance.

## B1. Statement

Let $A=\mathbb E P$ be doubly stochastic, $(Pv)_i=v_{P(i)}$, $Av=\lambda v$, $0<|\lambda|<1$. Sort $a_i=|v_i|$ in decreasing order, normalizing the **first** $h$ coordinates to mean square one. Use prefix means $\langle f\rangle$ and the corresponding norm throughout. Set

$$
V=a_1^2,\quad \rho=a_h>0,\quad Z=\langle a^{-2}\rangle,\quad
x=1-|\lambda|^2,\quad L=h x/|1-\lambda|.
$$

Use a positive lower bound $z\le |1-\lambda^2|/x$ with $z>2$, and write

$$
f=\frac{3.6(1+Vh/20)}{z(z-1.2)},\qquad F=\frac f{1-f},\qquad
K=10+22(Z-1)+6.9L^2+(2+.56h)F.
$$

One can use the bound $V\le1.4$ in $f$ throughout. Assume $0<f\le1/11$ and that one of the tables below applies. Thus $F\le .1$. Round $V$ up to a row and $Z$ up to a column. Each entry is the required **lower** bound on $h\rho^2$. Dashes are unused.

| $V$ | 1.015 | 1.030 | 1.045 | 1.060 | 1.075 | 1.090 | 1.105 | 1.120 | 1.135 | 1.150 | 1.165 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|1.15|18|20|21|22|23|24|26|28|31|35|40|
|1.20|19|21|22|23|24|26|29|32|37|43|52|
|1.25|20|22|23|25|26|29|33|38|46|57|75|
|1.33|22|24|26|28|32|37|45|58|79|—|—|
|1.40|23|26|29|33|40|50|67|—|—|—|—|

For $h\ge38$ the same comparison allows the following additional rectangles by averaging the error in the tangent estimate of B5.

| $V$ | 1.030 | 1.045 | 1.055 | 1.065 | 1.075 | 1.090 |
|---|---:|---:|---:|---:|---:|---:|
|1.10|17|17|18|18|19|20|
|1.15|17|17|18|19|20|22|
|1.20|18|18|20|21|22|24|
|1.25|18|20|21|23|24|28|
|1.27|18|21|22|24|26|30|

**Claim.** If $\lambda$ lies outside the filled regular $h$-gon, then $h<n$ and
$h(a_h^2-a_{h+1}^2)<K$. In the original scale multiply $K$ by the prefix mean square. We prove this assuming the pair lemma of B5, proved below with [the rational check](guard1376.py).

## B2. Good draws and the exact square

Suppose instead the prefix is full or the squared gap is at least $K/h$. Let $s=\pi/h$, $c=\cos s$, $g=2s$, $a=4\sin^2 s$. Rotate the target plane by the conjugate of the outward normal of a violated side. Denote the rotated target by $\lambda'$ and the rotated arrival vector on the prefix by $X$. Thus $\Re\lambda'>c$, $\mathbb E X=\lambda' v$.

A draw is good if it preserves the prefix, its lifted angles $\arg(X_i/v_i)$ lie in $[-1.30,1.30]$, and they sum to $\pm\pi$. A preserving draw has odd half-turn total modulo $2\pi$. Write $p,q$ for bad and good mass, $\mathbb E_G$ for a conditional good expectation, and $\mathbb E_B$ for an **unconditional** integral on the bad set. Define

$$
Y=\mathbb E_B\|X-v\|^2,\quad
\Gamma=1-\mathbb E\|X\|^2,\quad
\ell=\mathbb E\#\{i\le h:P(i)>h\}/h .
$$

Missing arrivals outweigh incoming ones. With $m=\langle v\rangle$, $M=\langle v^2\rangle$ this gives
$$
\Gamma\ge K\ell/h,\qquad |(1-\lambda)m|\le 2\sqrt V\ell,\qquad
|\mathbb E\langle(Pv)^2\rangle-M|\le 2V\ell .
$$

On a good draw put $\zeta=\exp(\pm is)$ with its own sign and $W=X/\zeta$. Let $b=\mathbb E_G\zeta$, $\mu=\mathbb E_G X$, $w=\mu-bv$. Write $V_G$ for the conditional variance of $X$ and set $D=x-\Gamma-qV_G$. The total variance is $x-\Gamma$. After the within-good part, the remaining nonnegative variance $D$ satisfies
$$
D\le 3Y+1.5p s^2+q\|w\|^2.                                      \tag{1}
$$
Indeed evaluate the variance about $bv$ and use $|1-b|\le s$. All terms multiplied by $q$ are taken as zero if $q=0$, in which case take $b=c$. No estimate divides by a small good mass.

Take two independent good draws, put $I=1_{\zeta_1\ne\zeta_2}$ and use
$$
E'=\|X_2-X_1\|^2,\quad T=\|W_2-W_1\|^2,\quad
J=\tfrac q2\mathbb E_G(E'-aI+40aI|m|^2),\quad
B=q a\mathbb E_G I,\quad U=\tfrac q2\mathbb E_G T .
$$

Since both draws have the same second moment, writing $\omega=\zeta_2/\zeta_1$ and undoing the common normal rotation gives exactly
$$
\langle(P_2v-P_1v)^2\rangle-a I M
=\omega^{-1}\langle(P_2v-\omega P_1v)^2\rangle .                  \tag{2}
$$
The right side has modulus at most $T$. The usual variance decomposition works also with complex squares. The modulus of the residual bilinear variance is bounded by the residual real variance $D$, by taking absolute values on the bad class and between class means. Thus
$$
\begin{aligned}
q(V_G-1+|b|^2)&=J-20 B|m|^2,\\
|(1-\lambda^2-B/2)M|&\le U+D+2V\ell,\\
|1-\lambda^2|\,|M|&\le x-\Gamma+2V\ell .
\end{aligned}                                                    \tag{3}
$$

The pair lemma gives $J\ge0$, $B\le2.4(x-\Gamma)$ and $U\le C_T J+1.5B|M|^2$. Bound the two copies of $|M|$ by the two different lines in (3). Use $\Gamma(x-\Gamma)\le x^2/4$, $\ell\le h\Gamma/K$ and $V\le1.4$. The coefficient of $U+D+2V\ell$ is at most $f$, since $(x-\Gamma)(x-\Gamma+2V\ell)\le x^2(1+Vh/(2K))$ and $K\ge10$. Therefore
$$
U\le (1+F)C_T J+F(D+2V\ell),\qquad
20B|m|^2/c\le 6.9 L^2\Gamma/K .                                  \tag{4}
$$
For the last estimate substitute the mean bound, use the same product inequality once and $20(2.4)V/(cK)\le6.9$.

## B3. Keep the reference fixed

For $q>0$ put $d=\langle\bar v w\rangle$, $w_\perp=w-dv$. Expanding the norm of $\mu$ and using $\Re b=c$ gives the exact identity
$$
\frac{2|b|^2}{c}\Re d
=-(V_G-1+|b|^2)-\|w\|^2-2\frac{\Im b}{c}\Im(\bar b d).
$$

For each draw the lifted coordinate mean $\langle\log(W/v)\rangle$ is zero in both parts. For $r=W_i/v_i$ and $\gamma=\arg(\zeta/b)$ the half-plane estimate in B4 gives
$$
|\Im(e^{i\gamma}(\log r-r+1))|\le |W_i-v_i|^2/(2\rho^2).
$$
Indeed $|\gamma|\le2s$ and $|\gamma+\arg r|\le 1.30+s<\pi/2$. Multiply by $|b|$ and average. Since $\|v-v/|v|^2\|^2=Z-1$ and this difference is orthogonal to $v$,
$$
|\Im(\bar b d)|\le |b|\big(\sqrt{Z-1}\,\|w_\perp\|+
                \mathbb E_G\|W-v\|^2/(2\rho^2)\big).
$$
The good variance of $W$ is $u=U/q$. Cauchy applied to the covariance of $\zeta,W$ gives
$$
|b|^2\mathbb E_G\|W-v\|^2
\le |b|^2u+(\|w\|+\sqrt{1-|b|^2}\sqrt u)^2.
$$
Write $t=\tan s/(c\rho^2)$ and $k=t(1+t s^2/(1/2-t))$. The contribution of the last expectation to the identity is bounded by
$t(u+\|w\|^2+2s\|w\|\sqrt u)\le k u+\|w\|^2/2$.
The table guarantees $t<1/2$, $k/c<.2$ and $k C_T<.90$.

Multiply by $q$, insert (1),(3),(4) and discard the nonpositive terms in $J$ and $q\|w\|^2$ since $.90(1+F)<1$ and $kF<1/2$. Use $c/|b|^2\le1/c$, $c/|b|\le1$ and $q\|w_\perp\|\le\sqrt{pY}$ by projection of $\mathbb E X=\lambda'v$. It follows that
$$
2q\Re d\le (6.9 L^2+.56hF)\Gamma/K
 +.6 F Y+.3 Fp s^2+2\tan s\sqrt{(Z-1)pY}.                             \tag{5}
$$

Twice the bad contribution to the support excess is $2p(1-c)-\Gamma-Y$. Add this to (5), which is trivial also for $q=0$. The mixed term is at most $.48Y+22(Z-1)p/h^2$ by Young since $(h\tan s)^2/.48<22$. This leaves $(1-.48-.6F)Y\ge .46Y$. Strict exteriority implies
$$
\left(1-\frac{6.9 L^2+.56hF}{K}\right)\Gamma+.46Y
 < \big[\pi^2(1+.3F)+22(Z-1)\big]p/h^2.                           \tag{6}
$$
Now $\pi^2(1+.3F)<10+2F$ on this range. Each leaking draw contributes at least $K/h^2$ to the integrand of $\Gamma$. For each preserving bad draw, $h^2\|X-v\|^2$ is at least $1.45h\rho^2$ if one angle exceeds $1.30$ in absolute value. Otherwise its angles sum to at least $3\pi$ in absolute value, giving at least $9\pi^2\operatorname{sinc}^2(.65)/Z>60$ by weighted Cauchy with weights $|X_i v_i|$ and AM–GM on their reciprocals. Here $\operatorname{sinc}(t)=\sin(t)/t$. The table checks $.46(1.45)h\rho^2>\pi^2+.3+22(Z-1)$. Thus every bad draw pays its share, contradicting (6), also when $p=0$.

**A sharper gap cap from the same calculation.** A crossing also contributes to $Y$. This matters in the finite part. Return to the original scale $a_1=1$ and let $l\le a_h$, $g_h=a_h-a_{h+1}$ and $\Delta=a_h^2-a_{h+1}^2$. Use the following refinement only at a proper cut where the ordinary comparison applies and $Z\le1.04$. If $h\Delta<8$ use $g_h\le l-\sqrt{l^2-8/h}$ when defined. Otherwise the squared gap in the normalized scale is also at least $8/h$. In (1)–(5) use 8 in place of $K$, $Vh/16$ in place of $Vh/20$ in $f$, and $8.6$ in place of $6.9$, since $20(2.4)V/(8c)<8.6$. Require the new $f\le1/11$ and $A_*=8.6L^2+.56hF<4$.

Spend $uY$ in Young's inequality for $u\in\{.10,.20,.30,.48\}$. With $b=.94-u$ and $P_*=\pi^2(1+.3F)+10.3(Z-1)/u$, the analogue of (6) is
$$
(1-A_*/8)\Gamma+bY<P_*p/h^2,
$$
since $(h\tan s)^2<10.3$. Preserving bad draws still pay their share, as $1.45(17)b>\pi^2(1.03)+.412/u$. Each crossing contributes at least $\Delta/h$ and $g_h^2/h$ to the respective integrands in the normalized scale, because the original prefix mean square is at most one. Hence
$$
2a_h g_h-(1-b)g_h^2=\Delta+b g_h^2<D_*=\frac{P_*}{h(1-A_*/8)}.
$$
The left side increases up to $g_h=a_h$. When $l^2>(1-b)D_*$ the resulting cap is $D_*/(l+\sqrt{l^2-(1-b)D_*})$. Take the larger of the two alternatives for the squared gap below and above $8/h$, then minimize over $u$. A failed side condition merely skips this refinement.

## B4. The elementary logarithm estimate

For $|\gamma|,|\gamma+u|<\pi/2$, $r=x e^{iu}$, $x>0$,
$$
\min(1,x)^2 |\Im(e^{i\gamma}(\log r-r+1))|\le |r-1|^2/2.
$$
Set $R=\max(x,1/x)$. Bound the absolute value of
$u\cos\gamma+(1+\log x)\sin\gamma-x\sin(\gamma+u)$ by $(R^2+1-2R\cos u)/2$. At $R=1$ divide by $1-\cos u$. The quotient is $\sin\gamma+\cos\gamma(u-\sin u)/(1-\cos u)$, increasing by $u\sin u\le2(1-\cos u)$ on $[-\pi,\pi]$. The same inequality gives the upper bound at $u=\pi/2-\gamma$, and conjugation gives the other endpoint. At that upper ray the radial derivatives for $x=R,1/R$ are $\sin\gamma/R-1$ and $(1/R-\sin\gamma)/R$. Both are bounded in modulus by $R-\sin\gamma$. Use conjugation again for the other ray. Inside the sector the gradient norms in the $R e^{iu}$ plane are $|R e^{iu}-1|/R$ and $|R e^{iu}-1|/R^2$, strictly smaller than the gradient norm of the bound for $R>1$. A positive maximum of either signed difference is impossible, since the quadratic dominates at infinity.

## B5. The pair lemma

Here $Z_*,V_*,R$ are the column, row and table entry. Write $s_1=\pi/R$. Take $s_*=s_1$ in the first table and $s_*=\pi/38$ in the second. Set $g=2s$, so $s\le s_*$ and $D'=E'-aI+40aI|m|^2$. The assertion used above is
$$
D'\ge0,\qquad a I\le 1.2 E',\qquad T\le C_T D'+3a I |M|^2.       \tag{7}
$$
Only opposite signs require proof. Order them so that the lifted angle differences $u_i$ have mean $g$. Their absolute values are at most $2.60$. Put $w_i=|X_{1i} X_{2i}|$, so $\langle 1/w_i\rangle\le Z$ and $w_i\ge\rho^2$.

In the absorption estimates of B3 use $\pi/(R\cos^2 s_*)$ as an upper bound on $\tan s/(c\rho^2)$. For the first table the slopes are at most $4\pi/18<.70$ and the translated angles have modulus at most $2.60+2\pi/18<\pi$. For the second use $4\pi/17<.80$ and $2.60+2\pi/38<2.8$.

**Two turns.** For $(|u|,B_0)$ bounded coordinatewise by either $(\pi,.70)$ or $(2.8,.80)$ and $|b|\le B_0$ use
$$
1-\cos u\ge bu-b^2 L_0(B_0)/2,\qquad L_0(t)=1+t^2/12+t^4/(40(1-t^2)).
$$
The positive maximum of $bu+\cos u-1$ is at $\arcsin b$ or an endpoint. Check the endpoints at the two maximum slopes by monotonicity of $ub-b^2/2$ in $b$ there. For $2.8$ bound the cosine above through degree 16. Integrate the arcsine series to bound the interior value, whose coefficients after division by $b^2/2$ start with $1,1/12,1/40$ and decrease.

For a mean turn $jg$ in radians, apply this line with $b_i=D/w_i$, $D=jg/(Z_* L_0(2j s_1/Z_*))$. Since $g/\rho^2\le2s_1$, the squared chord cost including its nonnegative radial part is at least $j^2 g^2/(Z_* L_0(2j s_1/Z_*))$. At $j=1$ this gives $a\le1.2 E'$. At $j=2$ use $u_i+g$ to obtain
$$
T_+=\|X_2-e^{-ig}X_1\|^2\ge a p_2,\qquad p_2=4/(Z_*L_0(4s_1/Z_*)).
$$
As $T+T_+=2\cos(g) E'+2a$, if $D'\ge ay$ the coefficient $2+(4-p_2)/y$ suffices in (7). Here $0<y\le.12$ is a scalar chosen by the check.

**One long cycle.** In the remaining case $E'<a(1+y)$. The relative permutation $P_1(i)\mapsto P_2(i)$ has a cycle with positive winding, since the total is one. Let $t$ be its omitted fraction. Its reciprocal sum divided by $h$ is at most $Z_*-t/V_*$. Apply the same line on that cycle with $D=(1+y)g$. This forces
$$
t<t_0\quad\text{for}\quad
t_0\ge V_*\left(Z_*-\frac1{(1+y)L_0(2(1+y)s_1)}\right).
$$
Indeed at or above the threshold that cycle alone costs at least $(1+y)g^2$. The check takes a positive upper rounding below $.4$.

**Using the second table.** The same two line tests work with an averaged bound on their error. For $l_i=a_i^{-2}$ put $M_*=h/R$. Then $l_i\le M_*$ and $\langle(l_i-1)^2/l_i\rangle=Z-1$. Expanding $l_i^3=1+3(l_i-1)+(l_i-1)^2(l_i+2)$ and applying Cauchy to the two permutations yields
$$
\langle w_i^{-3}\rangle\le\langle l_i^3\rangle
\le 1+(3+M_*^2+2M_*)(Z_*-1).
$$
For $D\le xs$ bound the mean of $w_i^{-1} L_0(D/w_i)$ by $Z_*+A(x)$, where
$$
A(x)=x^2\left(\frac1{12}+\frac{(xs_1)^2}{40(1-(xs_1)^2)}\right)
\left[s_*^2+(3s_*^2+s_1^2+2s_1s_*)(Z_*-1)\right].
$$
Indeed $D/w_i\le xs_1$ and $s M_*=s_1$. For the double turn choose $D=2g/(Z_*+A(4/Z_*))$, giving $p_2=4/(Z_*+A(4/Z_*))$. For the long cycle, subtract $t/V_*$ from the leading term and keep the whole error. This gives
$t_0\ge V_*(Z_*+A(2(1+y))-1/(1+y))$. Keep the single-turn bound unchanged.

**Fourier estimate for both tables.** Set $Q=1-t$, $d_j$ the Fourier coefficients on this cycle of length $Qh$ in its own order, $a_j=4\sin^2(\pi j/(Qh))$. A prime omits $0,1,-1$. Denote the off-cycle mass and energy divided by $h$ by $V_o,E_o$. Let $\eta=.075$, $d_*=1+1/\eta$, $\epsilon=(s_* /(1-t_0))^2$ and
$$
\beta(t)=2-t-V_*-(1+\eta)V_*t/(1-t)-\epsilon .
$$
Then $a/a_1\le Q^2+\epsilon t$. Indeed the derivative of $\operatorname{sinc}^2(\sqrt x)$ has magnitude at most $1/3$ here, by differentiating the cosine integral for sinc. Apply this to $s^2,(s/Q)^2$ and use $\operatorname{sinc}^2(s/Q)>2/3$. Also $a_j\ge3.7a_1$ on primed modes. Using $V_o\le V_* t$ and
$Q|d_0|^2\le ((1+\eta)V_*t^2+d_*|m|^2)/Q$, Parseval gives
$$
D'\ge E_o+Q\sum'(a_j-a_1)|d_j|^2
       +a_1 t\beta(t)+a(40-d_*/Q^3)|m|^2.                           \tag{8}
$$
Here $a_1/a\le Q^{-2}$ by monotonicity of sinc. These are four nonnegative charges. The rational check verifies $\beta(t_0)>0$ and $40>d_* /(1-t_0)^3$. Take $t_1=t_0$, or reduce it by checking $t\beta(t)>y((1-t)^2+\epsilon t)$ at $t_1,t_0$. Concavity gives the inequality between these endpoints, so (8) implies $t<t_1$.

**The two first harmonics.** Set $q_*=1-t_1$, $H=V_*(1+(1+\eta)t_1/q_*)$, and
$$
A_0=\frac{d_*}{q_*(40-d_*/q_*^3)},\qquad
C_e=\max\{H/\beta(t_1),A_0,1/2.7\}.
$$
The mass outside the two first modes, denoted by $N$, is bounded by $C_eD'/a$ by the last three charges in (8). In particular $|M-2Q d_1 d_{-1}|\le N$.

To distinguish the signs, $T_+=\cos(g)E'+a+2\sin(g)\Im\langle\bar X_1 X_2\rangle$ shows that the signed area divided by $g$ is at least $(p_2-2-y)/2$, using $a\ge g\sin g$. Off-cycle and primed modes contribute in modulus at most $(t_1+1/1.4)y$ to this quotient. Indeed on a cycle of length $l$ the ratio of the absolute sine multiplier to the nonzero energy multiplier is at most $l/(2\pi)$, or $l/(4\pi)$ off the first modes. Use $a\le g^2$ and $1/(2(1-1/3.7))<1/1.4$. Thus $Q|d_1|^2\ge m_0$ where
$$
m_0=\tfrac12\left(1-C_e y+q_*\big[(p_2-2-y)/2-(t_1+1/1.4)y\big]\right)>0.
$$

Put $S=1-s_*^2/6$, $C_m=(1+1/q_*)^2/(4S^2m_0)<3$. The negative first mode costs at most $a C_m |2Q d_1d_{-1}|^2$ in $T$, by the chord bound $g(1+1/q_*)$. By Young this is at most $3a|M|^2+a C_m 3N^2/(3-C_m)$. The positive mode costs at most $a t^2/(q_* S)^2$. The primed multiplier ratio relative to the second charge of (8) is at most $(1+1/\sqrt{3.7})^2/(1-1/3.7)<3.2$. On omitted cycles the nonzero chords have length at least $4/(th)$, so translation costs at most $(1+\pi t_1/2)^2 E_o+aV_o$. The main constant mode costs $aQ|d_0|^2$.

For clarity, let $P=3C_m y/(3-C_m)$. Allocate the preceding costs to the four charges in (8). For the term quadratic in $N$, if $c_i$ are the four charges divided by $a$ and $N\le\sum r_i c_i$ with $r=(0,1/2.7,H/\beta(t_1),A_0)$, use $N^2\le (\sum c_i)\sum r_i^2c_i\le y\sum r_i^2c_i$. The required $C_T$ is therefore the maximum of the earlier far coefficient and
$$
(1+\pi t_1/2)^2,\quad 3.2+P/2.7^2,\quad
\frac{H+t_1/(q_* S)^2}{\beta(t_1)}+P(H/\beta(t_1))^2,\quad A_0+P A_0^2.
$$

This proves (7). The check uses rational upper bounds on $\pi$, $s_*$ and $t_0$ and exact rational tests elsewhere. The estimates improve with $h\ge h\rho^2\ge R$ once the row is fixed. The 49 original and 30 additional rectangles all have $kC_T<.90$ in `guard1376.py`. The checker reads the two tables straight from `prefix1376.cpp` and uses rational arithmetic. The same proof works for a full prefix, with no change of constants.

# C. All orders from 450 with $d\ge60$

## C1. Uniform setup

Use the elementary reduction and starting geometry of A1–A2 at the actual order. Write
$$
q=e/d>1,\quad m=\lfloor n/d\rfloor,\quad r=\min(q+1,m+1),
\quad p=.66\min(m,q).
$$
The integer $m$ is either $\lfloor q\rfloor$ or $\lceil q\rceil$. Write $\alpha=b/d+t/(de)$, and denote the right ray by $c/e$ with $cd-be=1$. Suppose $\lambda$ is exterior on this ray, $0<t<1$. The polygon loss $E=1-|\lambda|$ satisfies
$$
E\le\frac{2\pi^2(1.002)}{d^3} w,\qquad
w=\min\{t/(mq),(1-t)/q^2\}\le\frac1{q(m+q)}.                    \tag{1}
$$
This uses only $d\ge60$ and the polygons of orders $md,e$.

The maximum mark has modulus one. Its first $d$ iterates have largest angular spacing at most $4\pi/d$. Projection gives a support lower bound $1-(d-1)E-2\pi^2/d^2$, hence every vertex has squared modulus at least $1-60/d^2$.

There are at least $pd$ vertices. Scale the forward derivative bound by $d/\pi$. The upper bound from A2 is at most
$$
1.01(qw/t+t/q)\le1.01(1/m+1/(m+q)).
$$
Indeed, $dE\le19.8/d^2$ and the return angle is at most $2\pi/d$. The factors from the cosine, Bernoulli and sine inequalities multiply to less than $1.01$. The expression $qw/t+t/q$ increases up to $t=m/(m+q)$ and decreases afterwards. Since $\min(m,q)(1/m+1/(m+q))\le1.5$, the count follows. In particular $p/r\ge.33$.

## C2. A single cut

Continue so long as every squared radius in the current prefix is at least $.585$, starting at $\lceil pd\rceil$. All radii are in the original scale in this argument. For $h\ge pd$, the mean square $S$ is at least
$$
.585+.33(1-60/d^2-.585)>1/1.4 .
$$
The Kantorovich bounds, obtained by averaging $(x-l)(1-x)\ge0$ after division by $x$ for $l\le x\le1$, give
$$
Z=S\operatorname{mean}a_i^{-2}\le1+.415^2/(4\cdot.585)<1.075,\qquad
LQ/h^2\le1.019
$$
where $L=\sum_{i\le h} a_i$, $Q=\sum_{i\le h}1/a_i$. Consequently B1 applies. In its notation $h\rho^2\ge .585h V$, which exceeds 40 since $h\ge.33n$. The chord estimates $d|1-\lambda|\ge6$ and $d|1-\lambda^2|\ge3.8$ follow from the two angular distances in A3. Hence its $L_{\rm chord}\le6.6/d$, $z\ge.095 d^2 q(m+q)$, $h/z\le.176$, $F\le.33h/z^2$, and $K<11.8$. Thus $h$ cannot be full, and at a proper cut
$$
\Delta_h=a_h^2-a_{h+1}^2<11.8/h .                                  \tag{2}
$$

For $\nu=\operatorname{dist}(h\alpha,\mathbb Z)>0$ use (W) with constant weights. Here $\pi/(Qa_h)\le\pi/(h\sqrt{.585})<.073$, so
$$
C_1(\nu+x)-C_1(x)\ge.999(2\pi^2/Q)\nu(\nu+2x).
$$
Put $A=ELQ/(.999\cdot2\pi^2)$. If $A<\nu(1-\nu)$ choose $0\le x\le1/2-\nu$ with $\nu(\nu+2x)>A$. Preservation alone costs more than the right side of (W), so $g_h\le EL+C_1(x)$. Let $x$ decrease to $(A/\nu-\nu)_+/2$, using zero directly if permitted. With $\Delta_h\le2g_h$ this gives
$$
\Delta_h\le 2hE+\frac{\pi^2}{h}(A/\nu)^2.                         \tag{3}
$$
Subtracting before estimating matters when the tilt is large and $\nu$ tends to zero.

## C3. The arithmetic core

Take an integer $l$ closest to $h\alpha$. Since the adjacent rays form an integer basis, the coordinates of $(h,l)$ have opposite signs or one vanishes. Two strictly positive coefficients would give $h\ge d+e$. Hence, up to simultaneous sign,
$$
(h,l)=j(d,b)-k(e,c),\qquad j,k\ge0.
$$
Write $s=h/d=|j-qk|$ and $V_0=jm+kq^2$. There is **no cancellation** in
$$
d\nu=jt/q+k(1-t)\ge w V_0,\quad
A\le1.023 w s^2/d,\quad A/\nu\le 1.023 s^2/V_0.                     \tag{4}
$$
We used $1.002\cdot1.019/.999<1.023$. As $r^2\le2q(m+q)$, $A\le 2.046/d\le.0341$. Whenever $1.065s^2<V_0$, the tilt condition holds. For $\nu\le.037$ use $1.023/1.065<1-.037$ and otherwise use $.037(1-.037)>.0341$. Combining (2) and (3),
$$
\Delta_h\le 2hE+\frac{P(j,k)}d,\qquad
P(j,k)=
\begin{cases}
\min(11.8/s,10.4s^3/V_0^2),&1.065s^2<V_0,\\
11.8/s,&\text{otherwise}.
\end{cases}
$$

Retain every pair with $p\le s<r$, discarding $k=0,j>m$ and $j=0,k>1$. Summing through any proper cut gives the following sufficient condition for the squared floor to persist:
$$
\frac{60}{d}+\frac{19.8(r^2-p^2)}{q(m+q)}+
\sum_{j,k} P(j,k)<.415d .                                           \tag{5}
$$
Indeed $\sum 2hE\le E d^2(r^2-p^2)$. The starting loss is at most $60/d^2$. Thus (5) inductively carries the proof to $h=n$, which the chord comparison excludes.

## C4. Summing by rows

Here is a hand verification of (5). Write $x=\min(q,m)$, $r=x+1$, $Q_0=q(q+m)$. All prices satisfy
$$
P(j,k)\le 13.4\,s^3/V_0^2
$$
since $11.8(1.065)^2<13.4$. Use the factor $10.4$ whenever $V_0>1.065s^2$. The first term of (5) is at most 1, and $n<rd$ by the two upper bounds on $n$. Its right side is at least $24.9$ and is strictly larger than $186.75/r$, since $450\le n<rd$.

Separate $k=0$ and the negative side $j-qk<0$ at $k=1$ as the two initial rows. For each integer $i\ge1$ pair the positive side at $k=i$ with the negative side at $k=i+1$. The two denominators $V_0$ are
$$
iQ_0+ms,\qquad(i+1)Q_0-ms.
$$
On each side the allowed $s$ are unit-spaced in $[p,r)$. We use $\sum_{i\ge1}i^{-2}<1.65$, for example by summing five terms and integrating from $5.5$ by convexity.

**The main range $x\ge2$.** Here $p\ge.66x$, $Q_0\ge2x^2$, and both denominators in pair $i$ are at least $iQ_0$ since $q^2\ge m$. The sum of cubes per side is at most $(r+.5)^4/4$ by integrating over unit intervals centered at the allowed points. For $x\ge3$, $2x^2>1.065(x+1)^2$, so every pair uses factor $10.4$. For $2\le x\le3$ allow $13.4$ on pair 1.

When $x\le15$ we have $m,q\le16$. The initial rows cost at most
$$
\frac{11.8}m+\frac{10.4}{m^2}\sum_{j=1}^{m-1} j
+\frac{11.8}q+\frac{10.4}{4q^4}(q-.5)^4 .
$$
Indeed, remove the endpoints $j=m$ and $j=0$ respectively. For the other terms $1.065(m-1)<m$ and $1.065(q-1)^2<q^2$. Use the same unit-interval integration up to $q-.5$ on the negative side. The last two terms together decrease with $q$. Thus with $u=1/x$ the entire left side of (5) is bounded by
$$
G_c(x)=1+9.9(.5644+2u+u^2)+5.2+18.4u+2.6(1-u/2)^4
+\frac{10.4\cdot1.65+c}{8}(1+1.5u)^4 ,
$$
taking $c=3$ up to $x=3$ and zero thereafter. The coefficients in $u$ are positive after expansion. Hence $G_c$ decreases and $(x+1)G_c(x)$ is convex. On $[2,3]$ the endpoint products are below $174,159$. On $[3,6.5]$ they are below $151,186$. On $[6.5,15]$ use $G_0(6.5)<24.71$. Finally for $x\ge15$ use $13.4$ throughout the two initial rows, replacing $5.2+18.4u+2.6(1-u/2)^4$ by $6.7(1+u)+3.35(1+u/2)^4$. At $x=15$ this modified bound is below $22.06$ and it decreases thereafter.

**When $m=1$.** Here $1<q<2$ and $r=2$. The middle term of (5) is below $35.30$. The two initial rows cost at most $11.8+11.8+.75$, the last summand allowing $s=q-1\ge.66$ with $V_0\ge1+1.66^2$.

In pair $i$ the first denominator is at least $2i+s$. On the negative side $j=(i+1)q-s>i-1$, so $j\ge i$ and
$$
V_0=j+(j+s)^2/(i+1)\ge 2i+2s-1 .
$$
The cubic prices using these lower bounds increase in $s$. There are at most two terms per side, dominated by $s=2,1$. For $i\ge2$ both denominators exceed $4.26$ since $s\ge.66$, so only the first pair needs the extra factor $13.4-10.4=3$. With $B=.75(1.65)-1=.2375$ bounding the sum over odd denominators starting at 3, the pairs therefore cost at most
$$
10.4[2(.65)+B+8(B-1/9)+B]+3(1/2+2/9+8/25)<32.11 .
$$
Including $60/d<.27$ gives less than $93.375=186.75/2$.

**When $m=2$, $1<q<2$.** Now $2<r<3$, $Q_0=r^2-1$. Multiply (5) by $r$. The first two terms together cost at most $3+63.6$ since $19.8r(r^2-.66^2)/(r^2-1)$ increases to a value below $63.6$. The initial rows cost at most
$$
8.5r+11.8r/(r-1)+.29r\le43.2+.87,
$$
by convexity. Here $8.5=10.4/4+11.8/2$ and $10.4(q-1)^3/(2+q^2)^2\le10.4/36$ by monotonicity.

On each side the cubic sum multiplied by $r$ is at most $r[r^3+(r-1)^3+(r-2)^3]\le2Q_0^2$. The difference factors as $(r-2)(r-1)(1+6r-r^2)$. In pairs $i\ge2$ the denominators are at least $iQ_0$ and $iQ_0-1\ge5iQ_0/6$ respectively, both above $1.065r^2$. These pairs cost at most $2(1+1.44)(.65)(10.4)$. On the first positive side use $2(13.4)$. On the first negative side $1\le j<2q$ and
$$
\sum_{j=1}^3 \frac{(q+1)(2q-j)_+^3}{(2q^2+2j)^2}<1 .
$$
Each term increases where positive by differentiation, and the sum at 2 is below one. This costs at most $13.4$, bringing the total below $184<186.75$. These alternatives exhaust $x<2$ and prove (5).

# D. All orders from 450 with $2\le d\le59$

We use **one decreasing lower bound for the radii, valid simultaneously for infinitely many orders**. No state in the angular budget, conditional backward pass or adjacent-break estimate from the finite argument is needed. The key is to count the cuts preserved by the same permutation. Every two consecutive preserved cuts in a window enclose a short invariant block. The angle forces each such block to be expensive. We can therefore give just one cut in the window the benefit of preservation for free.

## D1. Scale by the last proper cut

Use A1–A3 at the actual order $n$, with no padding. Put $N=n-1\ge L=449$, $\alpha=p/d+t/(de)$, $M=d\lfloor n/d\rfloor$. On a panel $t\in[t_0,t_1]$ set
$$
m=1-(d-2)/L,\quad b=1+1/L,\quad c=1-5/(Lm)^2,\quad w=\min(t_1,1/2).
$$
Both $M/N,e/N$ lie in $[m,b]$. With $r=|\lambda|$, the polygons give
$$
N^2(1-r)\le X=\frac{2\pi^2}{d^2m^2c}
       \min\{w(d-w),(1-t_0)(d-1+t_0)\}.
$$
Indeed, in the first polygon bound put $M/N=m$ first, then $e/N=m$ by monotonicity. The two envelopes switch at $1/2$. Put
$$
D=2\pi t_1/m,\quad f=\min\{1/m-t_0/(db),(1-t_0)(d-1+t_0)/(dmt_0)\},
$$
omitting the second term for $t_0=0$. In the forward return argument multiply the loss bound by $e/t$ **before** rounding. This gives
$$
T_0=\frac{\pi f/[c(1-dX/L^2)]+D/2}{1-D^2/(6L^2)},\qquad
l=\pi/T_0,\qquad
H=1-\frac{(d-1)X}{L^2}-\max\{bT_0^2/(2dL),D^2/(2L^2)\}.
$$
Thus the angular derivative bound is $T_0/N$. There are $k\ge lN$ hull vertices, all of radius at least $H$. The contradiction is immediate for $l>b$. The checker uses $l\ge.52$, $H\ge.98$, $dX\le14$ or subdivides.

Use $a_1=1$ as in A1. For every cut $h\ge k$ require
$$
V=1/\operatorname{mean}_{i\le h} a_i^2\le1.15,\quad
Z=\operatorname{mean} a_i^2\operatorname{mean}a_i^{-2}\le1.165,\quad
h a_h^2\ge40.                                                   \tag{1}
$$
Under (1) the cut cannot be full and
$$
h(a_h^2-a_{h+1}^2)<K=11.6+22(Z-1).                              \tag{2}
$$
Here are the constants in the chord comparison. The bounds in A3 give $d|1-\lambda|\ge3.6$ and $z=|1-\lambda^2|/(1-r^2)\ge.314N$. For $d\ge3$ use $d|1-\lambda^2|\ge3.8$. For $d=2$ use $|1-\lambda^2|\ge(1-2X/N^2)\sin(2\pi t/e)$ and $N^2(1-r)/t\le\pi^2/c$. Then $L_{\rm chord}\le 28b/(3.6N)$. With $u=3.6/L+.252b$,
$$
NF\le u/[.314(.314-1.2/L)-u/L]<2.69,\quad
6.9L_{\rm chord}^2+(2+.56h)F<1.6.
$$
The normalized $h\rho^2$ is at least $ha_h^2$. Scaling (2) back can only decrease the required constant.

## D2. Two bounds on one gap

Let $y=h/N\le1$, $G=N(a_h-a_{h+1})$, $P$ the probability of **preservation**, $C$ the expected exit count. Put $\mu=\operatorname{mean}a_i$, $R=\mu\operatorname{mean}(1/a_i)-1$ on this prefix. Work in units $N/\mu$ times the original expected cost. Total angular plus radial cost is at most $Y=Xy$. The radial part is at least $GC/\mu\ge G(1-P)$.

Apply the stopping argument of A5 with truncation $8/h$. Write
$$
v=(\pi T_0y-\pi^2)_+,\quad
j=\left(\pi-\sqrt{vRV}-\frac{\sqrt{(8-\pi)^2+v}-(8-\pi)}2\right)_+,
$$
$$
A=\frac{32/(Ly^2)}{1-32/(Ly)^2},\qquad
B=\left[Y-\frac{1-dX/L^2}{d}\left(\frac{2\pi t_0}{b}(1-D^2/(6L^2))j-yD^2/2\right)_+\right]_+ .
$$
Here $1/\mu\le V$ and $N(\sec(8/h)-1)\le A$. Subtraction from the total budget gives $(G-A)C/\mu\le B$. Hence
$$
(G-A)(1-P)\le B,\qquad G(1-P)\le B_0:=\min(Y,A+B).                \tag{3}
$$
For $G<A$ the first bound is automatic.

Let $\nu$ be a lower bound for $\operatorname{dist}(h\alpha,\mathbb Z)$. As in C2 use (W) at constant weights, with the common factor $.999$ valid since $\pi/(ha_h)\le\pi/\sqrt{40h}<.033$. Put
$$
T=\frac{.999\cdot2\pi^2}{y(1+R)},\qquad U=2\pi^2/y .
$$
For any $0\le x\le1/2-\nu$ tilt toward the half-turn, stopping there if the true distance is larger than $\nu$ and the half-turn is reached earlier. Write $c_x$ for the scaled minimum cost of the tilt actually used. It is at most $Ux^2$. The new distance is at least $\nu+x$, so preservation costs at least $c_x+T\nu(\nu+2x)$ by subtracting the two calibrated costs. The row equation adds at most $c_x$ to the expected budget. Consequently
$$
(G-Y-c_x)(1-P)+[T\nu(\nu+2x)-Y]P\le0.                            \tag{4}
$$
If $W=T\nu(\nu+2x)-Y>0$, set $D_x=Y+Ux^2$. We have $P<1$, $G\le D_x$ and by (3)
$$
G\le A+B+\frac{B(D_x-A-B)_+}{W+B}.
$$
Indeed for $G>A+B$, $P/(1-P)\ge(G-A-B)/B$, with $B=0$ immediate. Try $x=\min(1/2-\nu,(Y-B)_+/(T\nu))$. Also when $T\nu(1-\nu)>Y$ let $x$ decrease to $(Y/(T\nu)-\nu)_+/2$ and use $D_x$ alone. The tests are optional. Always use (2), which for a floor $a_h\ge z$ gives
$$
G\le\frac{K}{y(z+\sqrt{z^2-K/(Ly)})}.
$$
All these formulas work with upper bounds on $Y,A,B,U,K$ and lower bounds on $T,\nu,z$.

## D3. Pay once per window

At a real location $x$ collect every active cut $k\le h\le n-1$ with
$$
(h-d)/N < x\le h/N .
$$
We may restrict to an initial segment of the active cuts. At most $d$ cuts occur and their residues $q=hp\bmod d$ are distinct. If $y=h/N\in[u,v]$, use
$$
\nu_q=\max\{0,\min(q+ut_0/b,d-q-vt_1/m)/d\}.
$$
Let $g_q$ be the resulting bound on $G$, computing all $d$ even when fewer occur.

For a fixed permutation each pair of successive preserved cuts in this window encloses a preserved block of length $1\le j<d$. The angular mismatch of that block in turns is at least $(1-(d-1)/(Lm))/d$ modulo one. Each arrival has radius at least the window floor $z$. By $1-\cos(2\pi u)\ge8u^2$ for $|u|\le1/2$ and Cauchy, each block costs at least
$$
\frac{8z(1-(d-1)/(Lm))^2}{d^2(d-1)} .
$$
The blocks are disjoint, and the expected angular cost through the last cut is at most $Y/N$, using $Y=Xv$. Therefore
$$
\sum P_q\le 1+\frac{Yd^2(d-1)}{8Lz(1-(d-1)/(Lm))^2}.
$$
By (3), $G_q\le\min(g_q,B_0+g_qP_q)$. Sum these upper bounds by first assigning $\min(B_0,g_q)$ to each cut. Spend the displayed allowance at slopes $g_q$ in decreasing order, up to additional value $(g_q-B_0)_+$ at that slope. This elementary linear maximization gives the window bound $J(x)$, valid also on subsets by adding missing cuts with zero cost.

## D4. A one-dimensional comparison

Seek a decreasing step function $F$ equal to $H$ up to $a=\min(l,1)-d/L$ and constant past 1. The target is $a_i\ge F((i-1)/N)$. On a cell $(x_0,x_1]$ the relevant $y$ lies between $\max(l,x_0)$ and $\min(1,x_1+d/L)$. Use the floor $F(x_1+(d-1)/L)$. For moments take upper averages from zero through the upper end of the $y$ range, rounding that end up to a grid point. The integrands for $R,Z-1,1-1/V$ respectively are
$$
(1-F)^2/F,\qquad (1-F^2)^2/F^2,\qquad 1-F^2.
$$
These are increasing. Left sums through $h$ divided by $h$ are bounded by the integral averages through $h/N$. For the first two bounds expand the product of means about 1 and drop the nonpositive cross term. For full rank add at most $1/L$ times the last integrand value to each corresponding average at the last grid point.

Check (1) on every cell and at full rank. The remaining test, at each grid endpoint $u$, is
$$
\frac1d\int_a^u J(x)\,dx\le H-F(u).                              \tag{5}
$$
Here $J$ is the constant cell bound. Suppose the first failure of the radius estimates occurs at $i>k$. Use only the cuts $k,\ldots,i-1$, so every floor required for pricing them is already available. Each scaled gap occurs on a set of length exactly $d/N$ before $(i-1)/N$. Thus the left side through the first grid point at or beyond $(i-1)/N$ bounds $a_k-a_i$, contradicting (5). This explains why even a bound using later grid entries is noncircular. Full rank is now excluded by the chord comparison.

The checker starts at $F=H$, raises the running loss $H-F$ wherever (5) fails and keeps it nondecreasing. Its final pass recomputes all estimates using that very profile. All divisions round out at scale $10^{12}$. Roots are corrected by integer comparisons. A failure to find a profile leads to subdivision or explicit failure. No limit of the iterations is used.

The four parts now cover the stated range. For $n\ge450$, C and D use just the two B1 rectangles $(V_*,Z_*,R)=(1.4,1.075,40)$ and $(1.15,1.165,40)$, respectively. Their pair-lemma witnesses may be taken to be $y=.034,.065$. Part C needs no interval subdivision. Part D uses [the scaled checker](scaled1321.cpp) and passes 32,960 allocated grid cells with maximum angular denominator 1,024.
