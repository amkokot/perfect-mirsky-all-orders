# A single sorted sum for any number of deleted marks

Private research proof, 15 December 2026. A cyclic Fourier test gives a sign on an exchange of total column mass. The eigen-equations on all omitted rows give the other sign. A scalar separates the two signs or identifies a precise obstruction. Even the omitted points outside the hull of the retained points are allowed. The [example with all labels distinct](FOUR-STATES-FROM-FIVE-CLUSTERS.md) needs both signs.

## 1. The cut

Let $Az=\lambda z$ for a real doubly stochastic matrix. Partition its labels into $m\ge3$ groups $H_j$, each of size $r$, and a remainder $T$ of size $k\ge1$. Write $x_j$ for the group means, $\omega=e^{2\pi i/m}$, $C=\sum_j\omega^{-j}x_j\ne0$, $\phi_l=(2l+1)\pi/m$ and $c=\cos(\pi/m)$. Use real dot products and $s_j=e^{i(\arg C+\phi_j)}$. Indices of groups are cyclic.

Choose constants $h_j$ so that the function
$$
      p(u)=\max_j(s_j\cdot u-h_j)
$$
has **both** planes $j-1,j$ active at every label in $H_j$. The constants, up to translation, are forced by the mean equations $h_j-h_{j-1}=(s_j-s_{j-1})\cdot x_j$. Periodicity follows by the definition of $C$. For singletons the [half-mean turning lemma](ONE-CYCLIC-POTENTIAL.md) suffices. For arbitrary multiplicity the marks in a group can move along the common active segment or ray. Multiplying $s,h,p$ by the same positive constant is harmless if one also multiplies $|C|$ on the right of (1) by that constant.

Put $p_i=p(z_i)$, $P=\sum_{i\in T}p_i$, $U=\sum_{i\in T}z_i$. Set $\alpha_i=\sum_{a\in T}A_{ai}$. The entire argument uses
$$
 \boxed{\quad 0\le\alpha_i\le1,\quad \sum\alpha_i=k,\quad
 \sum\alpha_i z_i=\lambda U,\quad
 \sum\alpha_i p_i-P\le r|C|[c-\Re(e^{-i\phi_l}\lambda)]\quad}       \tag{1}
$$
for **all** $l$ with the same $\alpha$. Indeed the first three statements are the two mass constraints and the sum of the omitted eigen-equations. On retained row $a\in H_j$, evaluate the arrival against $s_{j+l}$. Its score is bounded by $h_{j+l}+\sum_i A_{ai}p_i$. Summing gives $r|C|\Re(e^{-i\phi_l}\lambda)\le r\sum h_j+\sum(1-\alpha_i)p_i$. The identity assignment at $l=0$ gives equality with $r|C|c=r\sum h_j+\sum_{i\notin T}p_i$. Subtract. This argument uses no permutation decomposition.

Hence if any side is violated, the omitted rows must buy a **strictly cheaper** set of $k$ columns in the fractional sense. In particular it is sufficient that the omitted labels already be $k$ cheapest. This contains the earlier inset test, with ties.

## 2. A sorted-sum criterion

For $U\ne0$, put $y_i=\Re(e^{-i\phi_l}z_i/U)$ for the side being tested. Denote the sum of the $k$ largest entries of a real array by $S_k$. A sufficient condition for that side is
$$
       S_k((a y_i-b p_i)_i)\le a c-bP,\qquad
       a,b\ge0,\quad a+b>0.                                         \tag{2}
$$
Choose weights separately on different sides. Indeed a violation would give $\sum\alpha_i y_i>c$ and $\sum\alpha_i p_i<P$. The weighted sum then contradicts (2), since a linear functional on the box slice $0\le\alpha\le1,\sum\alpha_i=k$ is maximized by the $k$ largest entries. If every side passes, $\lambda\in\Pi_m$. A convex combination of at most three powers of the $m$-cycle realizes that eigenvalue. This replaces the original witness whenever $m<n$.

The two endpoints are familiar. At $b=0$ one uses just the omitted sum. At $a=0$ one uses just the price comparison. **Intermediate weights can succeed when both endpoints fail on the same side.** When $U=0$, the first three constraints in (1) give $\sum\alpha_i z_i=0$. One may test $S_k((v\cdot z_i-p_i)_i)\le-P$ for any real planar vector $v$. This is exact for excluding a strict price improvement at zero total mark, by linear programming duality.

There is a direct procedure for (2). Normalize $a+b=1$. The difference of its two sides is convex piecewise linear on the unit interval. Its minimum occurs at an endpoint or a crossing of two affine scores. At most $\binom n2+2$ trial values suffice, regardless of $k$, even if the marks are repeated. Equal lines create no extra trials. This is a bound on scalar trial values, not the total cost of sorting. No assignment solver or tail polytope enumeration is needed.

## 3. What the test captures exactly

Map the box slice in (1) to $(\sum\alpha_i y_i,\sum\alpha_i p_i)$. The image is a compact convex polygon (possibly degenerate). It misses the open quadrant $(c,\infty)\times(-\infty,P)$ precisely when (2) holds. This is ordinary weak separation from an open convex set; its two infinite directions force the signs, and the corner fixes the threshold. This equivalence concerns the two strict signs. The separate row equations can still add information.

Equivalently, if $P$ is above the least possible price, form
$$
 Q=\left\{U^{-1}\sum\alpha_i z_i:\ 0\le\alpha_i\le1,\quad
        \sum\alpha_i=k,\quad \sum\alpha_i p_i\le P\right\}.
$$
Every achievable $\lambda$ lies in $\Pi_m\cup Q$. Condition (2) on all sides is equivalent to $Q\subseteq\Pi_m$: any exterior point at equal price can be mixed slightly toward a cheaper point while preserving a strict side violation. When $P$ is minimal the sign argument already suffices. For $k=1$ the polygon is exactly the closed price section with the exceptional label included, recovering [the one-value ray argument](PAYING-FOR-INTERIOR-MARKS.md). With multiple omitted labels (1) retains each individual column capacity. It relaxes the separate omitted row equations to their sum, so the two extensions have complementary strengths.

For the incident sides $l=0,m-1$ the omitted labels themselves have $\sum_{i\in T}y_i=c$. Condition (2) simply requires **each** omitted score to dominate **each** retained score. For the other sides, the available total slack is $a(c-\cos\phi_l)$. This distinction is useful when proving estimates for an entire family at once.

## 4. A single convex potential interpretation

The sorted sum has the identity $S_k(q)=\min_d[kd+\sum_i(q_i-d)_+]$ by taking a threshold between the two middle order statistics at the cut. For $b>0$, set $f(u)=(a/b)\Re(e^{-i\phi_l}u/U)-d/b$ and $g=\max(p,f)$. Then (2) at the minimizing threshold reads
$$
    \sum_i(g(z_i)-p_i)\le (a/b)c-kd/b-P.
$$
This reveals the price of changing the old potential even on the retained labels. In particular fixing all head prices in advance is unnecessary for the sorted test. The omitted plane and its threshold suffice. The unresolved simplification problem is how to choose groups when the angles are irregular. Failure at a particular grouping only describes that grouping.
