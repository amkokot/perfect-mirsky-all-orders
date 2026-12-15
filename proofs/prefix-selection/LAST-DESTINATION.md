# Keep the last destination when sorting a permutation

Research argument for review. The common feature of the small-order tests used here is that they charge a particular arrival at a very small mark. Discarding this information in a cycle reduction can destroy the estimate. The following strengthening of the [joint grid](JOINT-GRID.md) keeps the entire last row. It gives a quantitative result under weaker radius hypotheses than the [four-box](FIXED-FACTORS.txt) and [seven-pattern](SEVEN-PATTERNS.txt) calculations. Neither the old gap ceilings nor an order-13 theorem enter that result.

## A row can be fixed for free

Use the notation of (1) in JOINT-GRID. On a consecutive indecomposable block of length $m$, fix the destination $j$ of its last row in local ranks. The maximum over all permutations of this block with that destination and all phases is attained on a two-arm cycle **with the same destination**. Only the first $m-1$ factors must be nonincreasing. The last factor may be any nonnegative number.

To see this, start the adjacent-swap word at the identity by moving $j$ to the last position. This takes boundaries $j,j+1,\ldots,m-1$ in that order. The first $m-1$ arrivals are now sorted. Finish with inversion-increasing swaps in these positions to produce the actual permutation. Every boundary occurs since the block is indecomposable. Keep the entire first stage and one occurrence of each still missing boundary from the second. The retained word gives a two-arm cycle, by the insertion argument in JOINT-GRID. The last row is untouched after the first stage.

For every prefix and every arrival threshold, the retained word has at least as many arrivals below the threshold as the original word, by the prefix-count induction there. On the first $m-1$ rows the two lists have exactly the same arrival multiset. The positive-part argument for log products therefore applies to this shorter rectangle with its remaining columns in sorted order. The last log product is unchanged. The support at a common total turn can only increase, and the optimizing angles can be realized by propagation around the single cycle. As before, zeros follow by continuity. The singleton case needs no argument.

In particular any linear charge depending on $j$ can be used in the vertex reduction. For a charge involving only $a_m,a_j$ the joint recurrence needs **no extra state**. The closing edge is $m\to t$ and $a_t$ is already stored. If the last factor is out of order, use a sorted rearrangement upper bound in the rounding error or simply the largest factor times the radius sum. The example below has all factors ordered.

The [forest lemma](FOREST.md) extends the construction to an arbitrary fixed row, with polynomial grid cost, and gives an exact cycle reduction with any set of prescribed arrivals. The quantitative test below only uses the last row.

## A forbidden interval of radii in every ambient dimension

Let $A$ be doubly stochastic, $a_i=|z_i|$ in decreasing order, $a_1=1$. Suppose $|\lambda|\le1$, its argument in turns belongs to $[1/3,4/11]$, and
$$
\Re(e^{-iL}\lambda)\ge\cos(\pi/11),\qquad
\Re(e^{-iR}\lambda)\ge\cos(\pi/12),\qquad L=7\pi/11,\quad R=9\pi/12 .
$$
If $a_9\ge .800,\ a_{11}\ge .710,\ .235\le a_{12}\le .300$, then
$$
\boxed{\quad \|Az-\lambda z\|_1+|1-\lambda|\sum_{j>13}a_j>.0002 . \quad}
$$
Pad with a zero and fixed row for order 12. Thus an exact eigenpair in these projections and radius ranges must have tail mass beyond 13 greater than $.0002/1.82$. In orders 12 and 13 the radius interval is impossible. The bound rules out this particular profile, not the whole sector or all eigenvalues of these orders.

**Reduction to 13.** If the final entry is $y$, write the matrix as $[B,u;v,d]$ in block notation. When $d<1$, $B+uv/(1-d)$ is doubly stochastic and its residual on the remaining coordinates is the old residual there plus $u/(1-d)$ times the sum of the last residual and $(\lambda-1)y$. For $d=1$ simply restrict. Iterate the triangle inequality as in [CENSOR-RESIDUAL](CENSOR-RESIDUAL.txt).

**The charge.** At order 13, put $e=Az-\lambda z$. With $J=P(13)$ under the Birkhoff law, let
$$
U_J=\begin{cases}
-1.82a_{13} & J=13,\\
a_{12}-a_{13} & J=12,\\
-a_J-a_{13} & J<12 .
\end{cases}
$$
Then $\mathbb E U_J\le |e_{13}|$. Indeed isolate the $J=12$ term in the last row equation and use $|\lambda-p|\le1-p+1.82p$ for $p=\Pr(J=13)$. Here $|1-\lambda|\le2\sin(4\pi/11)<1.82$ by the angle and disk conditions. This is the last-row inequality from FINAL-BLOCK applied to the actual destination.

**The targets.** Put $B=(L+R)/2$. In the frame of $B$ the target lies in the triangle
$$
(.978249,.018115),\qquad (1,.139),\qquad (1,-.103).
$$
Indeed the first point is inward of both lines, their slopes have opposite signs in this frame, and the two other points at abscissa one bound the allowed ordinate interval there. Interpolate. The driver checks the four endpoint inequalities. For shifts $s_i$ from $B$ and nonnegative factors $b_i$ the target for a vertex $(X,Y)$ is
$\sum b_i a_i(X\cos s_i+Y\sin s_i)$. Test all three. Subtract $wU_J$ in (1). The expected score less the minimum target and charge is at least $-\|e\|_1$, since $b_i\le1$ and $b_{13}+w\le1$.

**Verification.** Use the shifts and factors already in [flat1091.json](flat1091.json) and [seven1107.json](seven1107.json), with their four and six cuts of the last radius, respectively. Replace their radius bounds by just the ones above and ordering. The endpoint $.285$ separates the two groups. Run `python3 -I -S -B lastrow.py` with [the driver](lastrow.py), [the kernel](lastrow.cpp) and these two files. The integer recurrence uses $K=96$. The rounding penalty on a nonsingleton is added as a linear term $T^2 b_i a_i/(8K^2)$ at each included rank by rearrangement, with the lower turn $T$ used throughout the continuous comparison before rounding. A singleton has no rounding loss. Angles, scales and directed bounds follow JOINT-GRID. The code checks the Machin enclosure, takes the trigonometric errors outward by $10^{-10}$ in the targets and block distances, and uses an integer Taylor upper bound for grid cosines. Each box must have upper score strictly below $-.0002$ after these allowances.

The largest of the ten checked upper bounds was $-2168479146390/10^{16}$. The first formulation with only $a_{11}\ge.710$ and no ninth-radius bound did not pass with these same prices. This identifies a limitation of that test. There is no corresponding witness claim.
