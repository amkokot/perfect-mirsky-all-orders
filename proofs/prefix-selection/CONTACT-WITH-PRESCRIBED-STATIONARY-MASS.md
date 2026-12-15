# Which role does uniform stationary mass play at stochastic contact?

Research note, 15 December 2026. A stationary law turns the boundary marks of a Markov chain into a step function on a circle of circumference one. At exact stochastic contact its eigenvalue lies on the radial segment to a self-correlation of that step function. The equal-weight case gives the regular polygon immediately, without a matrix factorization. The unequal-weight case gives a measure of how far from uniform an extremal stochastic chain has to be.

Let $A$ be irreducible row-stochastic with stationary law $p_i>0$, $\sum p_i=1$. Suppose $Ax=\lambda x$ for a nonreal $\lambda$ and every target $y_i=\lambda x_i$ belongs to the boundary of the two-dimensional hull $K$ of the marks. All source marks then belong to its boundary: a positive transition to a target on a supporting face must come from that face, and stationarity accounts for every source. Centering $\sum p_ix_i=0$ puts zero in the interior. Order the labels counterclockwise, with coincident marks adjacent, and set $s_i=\sum_{a\le i}p_a$. Let $X$ on the unit circle be $x_i$ on $[s_{i-1},s_i)$. For some $\delta\in\mathbb R/\mathbb Z$,
$$
        \lambda\in [0,c_p(\delta)],\qquad
        c_p(d)=\frac{\int_0^1\overline{X(t)}X(t+d)\,dt}{\int_0^1|X(t)|^2\,dt}.                   \tag{1}
$$

To see this, give source label $j$ mass $p_j$ and target row $i$ demand $p_i$. The coupling $p_iA_{ij}$ has these same marginals. Allocate consecutive source mass to the face groups in their circular order as in the [ordered contact proof](CONTACT-ON-THE-STOCHASTIC-BOUNDARY.md). A source at a vertex divides its mass in order among the preceding edge group, vertex group and next edge group. A source on an open side can serve only its side. Every group receives an arc whose length equals its total target weight. Cut that arc into intervals of lengths $p_i$ in the target order. Since the source and rotated target lists have the same ordering and weights, the provisional intervals are exactly $[s_{i-1}+\delta,s_i+\delta)$ for one common offset.

Write $w_i$ for their means. Within a face, $w_i,y_i$ both increase in a coordinate along the segment. Every upper tail of the target rows has weighted sum at most the integral over the largest part of the assigned supply of the same mass, which equals that upper tail's weighted sum for $w_i$. The total is equal. Abel summation in this scalar coordinate gives
$$
      \sum_{\rm face}p_i\bar y_i(w_i-y_i)\in[0,\infty).
$$
Indeed the common complex intercept cancels, leaving the squared length of the direction times a sum of the ordered target increments against nonnegative tail sums. Summing the faces yields $\bar\lambda c_p(\delta)\ge |\lambda|^2$ as a real inequality, proving (1). When $p_i=1/m$ the translated step intervals mix two adjacent cyclic shifts, and both shift autocorrelations are in $\Pi_m$. This is a short replacement for the positive-contraction part of the contact proof; the explicit factorization remains available there.

The hypotheses follow at the outer stochastic radius, or whenever the Perron gauge on the mark rays satisfies $rs=1$. The row Jensen inequalities sum to equality using stationarity. Its height vector is fixed by $A$, hence constant by irreducibility. Every target is on a supporting face of the level ball and therefore on the boundary of the mark hull. For a reducible stochastic matrix, any irreducible stochastic block with the selected eigenvalue can be treated separately; the statement here is about actual irreducible stationary witnesses.

## Finite and quantitative consequences

* **Only finitely many offsets matter.** The function $c_p(d)$ is continuous and affine on each interval between successive differences $s_i-s_j$ modulo one. In particular (1) puts $\lambda$ in a triangle with vertices zero and two neighboring knot autocorrelations. This uses at most $m(m-1)+1$ offsets for a given circularly ordered marking even when the stationary probabilities are irrational.
* **Rational population.** If the masses at all distinct boundary locations are integral multiples of $1/q$, the step function can instead be written on a uniform grid of $q$ intervals. Then $\lambda\in\Pi_q$, with an exact $q$-state circulant realizer. Combining equal locations first can reduce $q$. This specialization is consistent with the earlier [weighted quotient and uniformization construction](../weighted-quotient-uniformization-and-cluster-descent.md).
* **Discrepancy from equal masses.** Normalize $\max |x_i|=1$ and put $H_v=\min |x_i|>0$. Define
$$
    d_p=\tfrac12\bigl(\max_i(s_i-i/m)-\min_i(s_i-i/m)\bigr),
$$
including the endpoints $i=0,m$. Let $X_0$ give these same ordered marks intervals of length $1/m$, shifting the uniform grid by the midpoint of the two extreme discrepancies. Moving each boundary to its equal-grid position changes the step function in $L^1$ by at most
$$
       d_p\sum_i |x_{i+1}-x_i|\le 2\pi d_p .
$$
For the first bound, move the ordered boundaries on their periodic lifts by linear interpolation; integrate jump magnitude times the swept length. Both endpoint lists are nondecreasing. The second bound is the perimeter bound for a convex polygon in the unit disk (or integrate its projected widths). Both correlation numerators at a given offset and both squared norms consequently differ by at most $4\pi d_p$. Since each correlation numerator has modulus at most its squared norm,
$$
        |c_p(d)-c_0(d)|\le8\pi d_p/H_v^2 .
$$
The choice of origin on the interval circle has no effect on autocorrelation. Thus the exact contact witness satisfies
$$
  \operatorname{dist}(\lambda,\Pi_m)
      \le 8\pi d_p/H_v^2
      \le (4\pi/H_v^2)\,\operatorname{TV}(p,\mathrm{uniform}_m).        \tag{2}
$$
For the last inequality, the range of the cumulative deviations is at most the sum of all positive deviations. Hence an extremal stochastic eigenvalue outside $\Pi_m$ forces a definite imbalance in its stationary occupation of the $m$ labels. The actual cumulative deviations in the cyclic order can be much smaller than the total variation. More generally the same proof compares to an equal grid with repeated locations, using its chosen cumulative jump positions and the same perimeter-weighted bound.

These consequences concern exact contact. The [uniform stochastic gap](UNIFORM-STOCHASTIC-GAP.md) treats doubly stochastic witnesses before equality by a different estimate on circular sorting.
