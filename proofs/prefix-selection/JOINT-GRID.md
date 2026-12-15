# One finite optimization for the small-order cut tests

**Research lemma for review.** This is separate from the [proof from 40](PM-FROM-40.md). It gives a way to replace two exponential enumerations in a common small-order test by a polynomial-size calculation at any prescribed angular resolution. Its error decays quadratically. Whether this is fast enough to replace the individual small-order checks depends on their margins.

The [fixed-factor test](FIXED-FACTORS.txt) already gives the correct reduction. It optimizes a linear score on radius vertices, then prices a two-arm cycle on each indecomposable interval. The ideas of [BITONIC](BITONIC.txt) and [CYCLE-PRICE](CYCLE-PRICE.txt) are used below. The additional step is to carry one unfinished radius and one integer angle total in the same recurrence. There is no need to list the vertices, cycles or partitions. The argument includes zero radii and an obtuse optimal phase error.

## The optimization

Take $b_1\ge\cdots\ge b_n\ge0$, fixed row directions $\psi_i$ in radians, a real linear target $c\cdot a$ and an additive block charge $q(J)$. The radii are nonincreasing with $0\le L_i\le a_i\le U_i$, both bound lists nonincreasing. Split each permutation $P$ at every preserved initial segment, giving consecutive indecomposable intervals $J$. Maximize
$$
\sum_i b_i a_{P(i)}\cos(\phi_{P(i)}-\phi_i-\psi_i)
    -c\cdot a-\sum_J q(J)                                             \tag{1}
$$
over radii, permutations and phases. Write $M$ for the answer. If this is used for PM, require $c\cdot a$ to lower-bound $\sum b_i a_i\Re(e^{-i\psi_i}\lambda)$ and $\mathbb E\sum_J q(J)\le0$ on a putative witness. A strictly negative upper bound on $M$ contradicts the row equations averaged over the doubly stochastic law. A minimum of finitely many linear lower targets is handled by checking each one. The argument permits **different phases on different draws** in the maximization. Failure to exclude says nothing about whether one eigenvector works for all draws.

For $J=[l,h]$ put $T_J=\operatorname{dist}(\sum_{i\in J}\psi_i,2\pi\mathbb Z)\le\pi$. For a resolution $K\ge1$ replace the score on each block by
$$
\max_{\substack{z_i\in\mathbb Z_{\ge0}\\\sum_{i\in J}z_i=K}}
\sum_{i\in J} b_i a_{P(i)}\cos(T_J z_i/K).                            \tag{2}
$$
Use only single cycles with one increasing arm from $l$ to $h$ and one decreasing arm back, covering every rank once. Include singleton loops. Restrict radii to the at most $2n$ levels in the union of the bound lists. Call this optimum including the original target and charges $M_K$. Then
$$
M_K\le M\le M_K+\frac{\pi^2}{8K^2}\sum_i b_i U_i .                  \tag{3}
$$
More precisely the upper test may add $T_J^2\sum_{i\in J} b_i U_i/(8K^2)$ to each block **inside** the maximization. Rational lower bounds on the $T_J$ also give an upper test, by monotonicity of the continuous maximum. The lower inequality in (3) uses exact turns.

## Why the reduction is exact before rounding

For fixed phases and permutation the objective is linear in the radii, so take a vertex. At a vertex each maximal constant run touches some bound, since otherwise the run could move both ways. It suffices to admit every feasible ordered list from the endpoint levels.

On an indecomposable block restrict the adjacent swaps of a reduced word for $P$ to one occurrence of each boundary. All occur since each cut breaks. The resulting permutation $Q$ is a two-arm cycle. In fact the last boundary swap commutes past all but its neighbor and can be put first or last, inserting the largest label on either side of the preceding largest. The retained word has at least as many arrivals $\le t$ in each prefix as the full word. To see it, track the complementary counts $N_k$ of arrivals $>t$ through each swap. In the full word a swap at $k$ increases inversion count and updates only $N_k$, to $\min(N_{k-1}+1,N_{k+1})$. This is a nondecreasing function of the other counts and an upper bound even if the swap is skipped. Induction proves the claim.

Thus the log products $\log b_i+\log a_{Q(i)}$ majorize the corresponding list for $P$ when positive. For every $s$, the array $(\log b_i+\log a_j-s)_+$ has nonnegative adjacent mixed differences by convexity. Summing against prefix counts gives the positive-part criterion, and the total log sums coincide.

For log products $x$ the relaxed block score is
$$
H(x,T)=\max_{u_i\ge0,\ \sum u_i=T}\sum_i e^{x_i}\cos u_i .
$$
Indeed the original absolute principal errors sum to at least $T$, and shrinking to total $T$ can only help. This score increases under majorization. For a direct proof use a single spread of two entries $x_i\ge x_j$ to $x_i+t,x_j-t$. Pair the larger coefficient with the larger cosine in a maximizing list. For these two angles the larger cosine is nonnegative, since their sum is at most $\pi$. The derivative
$e^{x_i+t}\cos u_i-e^{x_j-t}\cos u_j$ stays nonnegative for $t\ge0$. Use the elementary two-coordinate characterization of majorization. Zero factors follow by continuity. The same proof applies to (2).

The cycle $Q$ realizes the optimizing angles. Give them one common sign so their sum cancels the block direction sum modulo a turn. Propagating the phases around the cycle then closes. The partition is unchanged. This realization concerns only a score with freely chosen phases.

## Quadratic rounding error

For $T>0$ take an optimal list $u$ on this cycle. Round $K u_i/T$ to adjacent integers with unchanged sum and the correct marginal means. Such a rounding exists since the vector of fractional parts, with integral sum, lies in the convex hull of zero-one vectors of that sum. At a vertex two fractional coordinates could be perturbed against each other, and exactly one fractional coordinate is impossible. The rounded angle has mean $u_i$ and variance at most $T^2/(4K^2)$. Taylor's inequality for cosine gives expected loss at most $T^2/(8K^2)$ times its coefficient. The coefficient sum on the block is at most $\sum b_i U_i$ by rearrangement. Some deterministic rounding achieves the average bound. When $T=0$ every allocation works. This proves (3).

## Recurrence and check

Keep the best closed-partition values indexed by last rank and last radius. To add $[l,h]$ initialize from the table at $l-1$ with any allowed next radius. Start both arms at $l$. With ranks through $k<h$ included, keep
$$
(s,t,a_k,a_t,m).
$$
Here $s$ lacks an outgoing edge and $t$ lacks an incoming edge. One of them is $k$. The integer $m$ is the angle budget already spent. On adding rank $j=k+1$, choose its radius at most $a_k$, pay its linear target once and either append $s\to j$ or prepend $j\to t$. Choose the integer amount spent on that edge. The corresponding rewards use only $b_s a_j$ or $b_j a_t$. At $j=h$ add both edges and exhaust the budget. Subtract the block charge, include the error allowance and update the closed table at $h$ indexed by $a_h$. A singleton pays its one edge directly. This proves the state contains everything needed, including the radius when a later row finally supplies the pending arrival.

With $D\le2n$ distinct levels a direct implementation costs $O(n^4 D^3 K^2)$ arithmetic operations and $O(n^2D^2 K)$ working space. Per block there are $O(n^2)$ endpoint pairs over all layers, $D^2(K+1)$ attached states and at most $O(DK)$ updates per state. The estimate assumes precomputed cosines and charges. The dependence on resolution matters. A small margin can make this slower than a specialized check.

[Reference code](grid1378.py) accepts rational lower turn bounds in radians, integer radius levels and row factors, and rational target coefficients and charges. It rounds cosine up through Taylor degree 28 and then up to a multiple of $10^{-12}$. Run `python3 -I -S -B grid1378.py`. Fifteen small tests through order five matched exhaustive enumeration of all ordered level lists and all permutations with one relaxed total per indecomposable interval, using the same rounded rewards. These are checks of the recurrence. No low-order PM certificate is inferred.

## A real application at order 13

The recurrence replaces the vertex and cycle enumeration of [FIXED-FACTORS, section 3](FIXED-FACTORS.txt) on all four boxes in the $(3,11)$ sector. It uses that section's three projection bounds and [FINAL-BLOCK, section 1](FINAL-BLOCK.txt) as inputs, with the original [factors and shifts](flat1091.json). Conditional on those inputs and the preceding radius bounds, this recovers the implication $a_{12}>.285$. The rest of the order-13 argument is separate.

The final-block charge here is linear in the radii of the block. The vertex argument still holds and the recurrence just adds each coefficient to its row's target at the moment the radius is chosen. Explicitly let $w,u$ multiply the two columns in FINAL-BLOCK, let $c=\cos(\pi/12)$ and $d=\cos(9\pi/12)$. For the final interval starting at rank $l$ (one-based), subtract these charges from the score.

| Start | Charge |
|---|---|
| 13 | $(-1.82w+u(c-d))a_{13}$ |
| 12 | $(w-u)a_{12}+(uc-w)a_{13}$ |
| earlier | $(-w-u)a_l+(uc-w)a_{13}$ |

Run `python3 -I -S -B grid13.py` alongside [the integer recurrence](grid13.cpp) and the original JSON. The [driver](grid13.py) checks the source hash and box boundaries. It tries all three targets on every box at $K=64$. The block distance is rounded down before applying the grid bound. The factor and radius scales are $10^6$ and $10^3$, with a further factor $10^7$ for the trigonometric bounds. The alternating Machin sums bound the error in $\pi$ by $10^{-15}$. For the three projections the trigonometric arguments are below 4 in modulus, so truncation through degrees 30 and 31 costs less than $10^{-15}$ per function. Each shifted argument changes by at most $2\cdot10^{-15}$ and the distance calculation has at most 13 row terms and 16 additional copies of $\pi$. The $10^{-10}$ allowances dominate these errors, including the products in the targets. For grid cosines round the nonnegative angle down again to a multiple of $10^{-9}$ and use the even Taylor upper polynomial through degree 20. All subsequent score roundings favor the putative witness. Signed overflow checks are enabled.

The upper bounds on (1), including the rounding allowances and maximized over targets, in units of $10^{-16}$ were
```
0   -11158232152840
1   -86686023719109
2  -175836229986267
3  -305546779213701
```
Thus the smallest certified separation exceeded $.00111$. The original calculation checked $400+400+400+300$ vertices and obtained a stronger margin. The point here is that one recurrence suffices for all of them. The program does not generate their list or a list of the possible cycles.
