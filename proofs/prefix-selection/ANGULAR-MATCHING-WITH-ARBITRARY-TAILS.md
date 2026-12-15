# A cyclic matching criterion for an entire numerical range

Research note, 15 December 2026. This is a geometric sufficient condition for ordinary Perfect–Mirsky. The labels may be nonuniform and can include interior points. There is also a version with any number of arbitrary inner coordinates. The general proof of ordinary PM already in the project is independent of these sufficient conditions.

## 1. When angular order suffices

Write $\Pi_m$ for the filled regular polygon of the $m$th roots of unity. List nonzero distinct-angle marks $x_1,\ldots,x_m$ in positive order about zero, close up the polygonal path and suppose each successive angular gap is less than $\pi$. Orient the path positively. At a point of argument $\gamma$ on an open segment let $b$ be the signed angle of the tangent minus $\gamma+\pi/2$, using the branch in $(-\pi/2,\pi/2)$. Let $B$ be the spread of these biases. Put
$$
S=\sum|x_i|^2,\qquad v=\min |x_i|,\qquad a=\pi/2-B.
$$
Assume $a>0$ and
$$
   4v^2\sin^2(a/2)\ \ge\ 2(1-\cos(\pi/m))S.                 \tag{1}
$$
Then $x^*P x/S\in\Pi_m$ for **every** permutation matrix $P$, and consequently for every convex mixture. No eigenvector equation is required. Coincident copies of a mark on a valid path are allowed by inserting zero-length edges or taking limits. The path can be nonconvex.

Fix a side normal of argument $\phi=(2j+1)\pi/m$. An assignment has normalized side score $S^{-1}\Re\sum_i\bar x_i e^{-i\phi}x_{P(i)}$. If any target misses its rotated source by angular distance at least $a$, its squared distance alone is at least $4v^2\sin^2(a/2)$. Since both arrays have squared norm $S$, the score is at most $\cos(\pi/m)$.

Otherwise lift angles to the line. Every destination lies in its row's translated interval $[\gamma_i+\phi-a,\gamma_i+\phi+a]$. The sources, the two endpoints of these intervals, and the periodic extension of destination indices all advance by one full turn after $m$ rows. Uncross an adjacent inversion of destination indices, swapping these two entries and all their periodic translates. Both destinations stay in both row intervals. At any source location on the intervening arc and any target location between the two inverted destinations, the angular difference after rotation by $-\phi$ is in $[-a,a]$. Indeed the entire target interval lies above the larger of the two lower bounds and below the smaller of their upper bounds. The tangents therefore differ by at most $a+B\le\pi/2$. Integrating the nonnegative dot product of the two unit tangents over the source and destination arcs shows that the swap increases the side score weakly. This integral is exactly the dot product of the two chord increments. At a corner take the tangent on each adjacent open segment.

For finiteness use the sum over one period of $(P(i)-i)^2$ in lifted **index** coordinates. Each swap decreases it by twice the positive destination-index difference, including swaps across the period boundary. The terminal strictly increasing bijection of the integers is a translation. The corresponding cyclic shift has numerical range contained in $\Pi_m$, by diagonalizing the shift. All $m$ side inequalities follow.

A simple computable bound uses adjacent arguments separated by $2u$. At their midpoint the tangent bias has absolute tangent
$$
 \frac{|r_{i+1}-r_i|}{r_{i+1}+r_i}\cot u.
$$
At either endpoint its bias changes by at most $u$. In particular, if every half gap is at most $d$ and $|\log r_{i+1}-\log r_i|\le 2Lu$ for each gap, then $B\le2(d+\arctan L)$. This uses $\tanh(Lu)\le Lu$ and $u\cot u\le1$. This gives a criterion on the ordered marks even when some locally bend inward. A failed slope test identifies the two labels responsible.

## 2. Arbitrary tails and a dual characterization

Let $A$ be doubly stochastic, $Az=\lambda z$, and let $x$ consist of its outermost $m$ marks. All remaining marks have modulus at most $t\le v$. Suppose the head satisfies §1 and
$$
           v(v-t)\ \ge\ (1-\cos(\pi/m))S.                         \tag{2}
$$
Then $\lambda\in\Pi_m$ for any number and arrangement of tails. When there are no tails the second condition is unnecessary. To see it, decompose $A$ into permutations and read only the head rows. Preserving permutations satisfy §1. For a leaking permutation let $y_i=z_{P(i)}$ in the head rows. At least one arriving tail replaces a head. Thus
$$
 2\left(S-\Re\sum_i \bar x_i e^{-i\phi}y_i\right)
   = S-\sum_i|y_i|^2+\sum_i|x_i-e^{-i\phi}y_i|^2
   \ \ge\ v^2-t^2+(v-t)^2=2v(v-t).
$$
Averaging and using the head rows of the eigen-equation gives the claim. This treats a whole radial band by one comparison. No separation or exchange hypothesis is imposed between individual tails.

There is an exact way to improve (2) for a specified head. Fix $\phi$, use $C_{ij}=\Re(\bar x_i e^{-i\phi} x_j)$, and choose row prices $u_i$ and nonnegative column prices $w_j$. The inequalities
$$
 u_i+w_j\ge C_{ij},\qquad u_i\ge t|x_i|,\qquad
 \sum_i u_i+\sum_j w_j\le S\cos(\pi/m)                              \tag{3}
$$
are necessary and sufficient for **every possible assignment of these rows, allowing as many freely placed disk targets as desired**, to pass that side. To prove this, maximize over partial head matchings, awarding $t|x_i|$ per unmatched row. The matching polytope is integral by bipartite assignment (add private dummy columns); its linear programming dual is (3). Every optimum can be attained with suitably phased distinct dummy labels, and its partial permutation can be completed on the remaining rows. For an actual fixed doubly stochastic eigenproblem, (3) remains a sufficient test. The additional eigen-equations on the remaining rows can still help if the test fails. For a regular unit head the constant choice $u_i=\cos(\pi/m), w_j=0$ certifies every $t\le\cos(\pi/m)$; this threshold is sharp for the stated arbitrary-assignment problem by taking all dummies. Thus a direct assignment price can improve the required radial separation by a factor of order $m$. The regular case is a calibration; regular-head neighborhoods have separate [earlier proofs](../order-100-systematic/regular-neighborhood-theorem.md).

## 3. Round convex hulls and a hand bound

Scale the maximum modulus to one. For a convex perimeter containing the disk of radius $H>0$ about zero, a support line at $x$ gives $|b|\le\arccos H$: its outward unit normal has dot product at least $H$ with $x$, and $|x|\le1$. This applies everywhere on an edge. Thus (1) follows if
$$
 H\ge 1/\sqrt2,\qquad
 v\,[H-\sqrt{1-H^2}]\ \ge\ \sqrt{2m}\,\sin(\pi/(2m)).              \tag{4}
$$
For each $m\ge12$ this class of vectors has joint assignment range exactly $\Pi_m$. Inclusion is (4), and the class contains the regular unit $m$-gon ($H=\cos(\pi/m),v=1$); its cyclic shifts attain the vertices, so their mixtures fill the polygon.

Here is an order-uniform illustration with no angular subdivision, chord-coefficient tables or computational input. For $n\ge128$, **any eigenvector with all $n$ marks on the perimeter of its convex hull gives ordinary PM**. Suppose $\lambda=re^{i\theta}$ outside $P_n=\bigcup_{m\le n}\Pi_m$. Ignore real eigenvalues, already in $P_n$. The hull $K$, scaled to unit circumradius, satisfies $rR_\theta K\subseteq K$ by row stochasticity. Some $1\le q\le17$ has $\delta=2\pi\|q\theta/(2\pi)\|\le2\pi/18$, by the circle pigeonhole principle. If $\delta=0$, the ray through the corresponding root up to radius one belongs to $P_n$. Otherwise $M=q\lfloor n/q\rfloor\ge n-16$. The radial log of $\Pi_M$ is Lipschitz with constant $\tan(\pi/M)$, by the cosine side formula. At the nearest $q$-root the radial value is one, so
$$
          -q\log r\ \le\ \delta\tan(\pi/M).
$$
The iterates of a unit vertex by $\lambda^q$ for $0\le j<\lceil 2\pi/\delta\rceil$ have angular gaps at most $\delta$ and moduli at least $\exp[-2\pi\tan(\pi/M)]$. Each support direction has a sample within $\delta/2$, giving
$$
       H\ \ge\ e^{-2\pi\tan(\pi/(n-16))}\cos(\pi/18)>.824 .
$$
For example $\tan(\pi/112)<.0281$ by $\sin s\le s,\cos s\ge1-s^2/2$, and $2\pi\cdot.0281<.177$. The cubic lower Taylor bound on $e^{-.177}$ and $1-(\pi/18)^2/2$ give the stated product. Every perimeter mark has $v\ge H$. Consequently the left side in (4) exceeds $.824(.824-.567)>.211$, while the right side is at most $\pi/\sqrt{2n}<.197$. Apply §1, contradicting $\lambda\notin P_n$.

Both the cut and the geometry have explicit failure conditions. When all outer marks are ordered, one must lose the angular slope, the far-angle price (1), or the tail separation (2). The flexible alternative (3) uses exactly the missing head-column prices. An analytic estimate of these prices for a rounded but nonregular head, sharp enough to admit a crowded interior layer, is a concrete replacement for a new family of order checks. Earlier [gauge transport](ONE-GAUGE-TRANSPORT-IDENTITY.md) provides radial information for trying to establish its hypotheses.
