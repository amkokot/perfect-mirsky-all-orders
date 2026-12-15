# Convex-perimeter witnesses from order nineteen

**Research result for independent review.** Let $n\ge19$, let $A$ be doubly stochastic and $Az=\lambda z$ with $z\ne0$. If all the coordinates of $z$ lie on the perimeter of their convex hull, then $\lambda\in P_n=\bigcup_{j\le n}\Pi_j$. Multiplicities and collinear marks on an edge are allowed. The proof uses the [angular matching criterion](ANGULAR-MATCHING-WITH-ARBITRARY-TAILS.md), rotation of a planar convex hull, and a small scalar check for orders 19–39. From order 40 it is by hand. This is a simplification for the specified class of witnesses. The project's proof for general witnesses at these orders has more dependencies.

We can assume a nonreal eigenvalue outside $P_n$. Its nonzero eigenvector has zero sum and spans the plane over the reals as a set of marks, so its hull $K$ contains zero in its interior. Normalize the circumradius about zero to one. Write $\lambda=re^{2\pi i\alpha}$. Then $\lambda K\subseteq K$. The two initial sectors adjacent to angle zero are excluded for every row-stochastic matrix by the [stationary circulation inequality](EXACT-COMMON-BOUNDARY.md). A ray through a root of order at most $n$ is already covered. After conjugation the remaining ray lies between Farey neighbors $p/d$ and $p/d+1/(de)$ with $2\le d<e\le n$, $d+e>n$. We can reflect the order of the endpoints by conjugation so that the smaller denominator is on the left. Write $\delta=2\pi d(\alpha-p/d)\le2\pi/e$, $M=d\lfloor n/d\rfloor$, $T=\tan(\pi/M)$. All these claims concern whole radial regions.

## A hand proof from 40

Because $\Pi_M$ already reaches the unit circle at $p/d$, its side formula gives $-d\log r\le\delta T$. The first $d$ iterates of a unit vertex have a maximum angular gap at most $2\pi/d+\delta$. Indeed their angles arise by moving the $d$ evenly spaced roots forward by offsets in $[0,(d-1)\delta/d]$. This gap estimate needs no ordering assumption on the perturbed points. An empty arc longer than $2\pi/d+\delta$ would contain an original root at distance at least $\delta$ from its right endpoint.

Advance each seed by steps of $\lambda^d$, at most $\lfloor(2\pi/d+\delta)/\delta\rfloor$ steps. The new points have gaps at most $\delta$, since they fill each original gap forward up to a terminal interval of at most $\delta$. Every used exponent divided by $d$ is at most $2\pi/(d\delta)+2$. Therefore $K$ contains a centered disk of radius at least
$$
     H=\exp[-(2\pi/d+2\delta)T]\cos(\delta/2).                    \tag{1}
$$

For a perimeter point of argument $\gamma$ and a supporting normal of argument $\beta$, invariance under the same return gives
$$
 \tan(\beta-\gamma)\le\tau
 =\frac{r^{-d}-\cos\delta}{\sin\delta}
 \le\frac{T e^{T\delta}+\delta/2}{1-\delta^2/6}.
$$
Here $1-\cos\delta\le\delta^2/2$ and $e^u-1\le u e^u$. In the other direction the disk yields $\beta-\gamma\ge-\arccos H$. For $d=2$ one improves the positive bound to $T+(1+T^2)\tan(\delta/2)/2$ by squaring $r^{-1}\le\cos(\delta/2)+T\sin(\delta/2)$ from the exact polygon side. Consequently $v\ge H$ and the good angular cutoff is at least $a=\pi/2-\arccos H-\arctan\tau$.

All $n\ge40$ use the same four coarse estimates. The columns headed $H_0,\tau_0$ are outward bounds.
   
| denominator $d$ | lower bound for $M,e$ | $H_0$ | $\tau_0$ |
|---|---:|---:|---:|
| 2 | 39 | .750 | .123 |
| 3 through 6 | 34 | .790 | .190 |
| 7 through 13 | 28 | .850 | .232 |
| 14 and above | 21 | .840 | .314 |

Indeed $M,e\ge n-d+1$ and both are strictly above $n/2$. Substitution in (1) and the displayed slope bounds proves the table. On each row $H\sin(a/2)>1/4>\pi/(2\sqrt n)\ge\sqrt n\sin(\pi/(2n))$, as checked by the short rational script. For example, bound $\sin(\arccos H_0+\arctan\tau_0)$ above by $\sqrt{1-H_0^2}+H_0\tau_0$. With $S\le n$, (1) of the matching theorem applies directly.

## Orders 19–39

The code only bounds the same three geometric quantities: inradius, positive tangent bias and negative tangent bias. It uses the two incident regular polygons for a radius lower bound $r\ge 1-E$ and the [whole-edge and return estimates A2](SMALL-ORDERS.md) (also [the underlying proof](PM-FROM-40.md)). The disk and the vertex-count lower bound are those in A2, including its whole-edge variance refinement. Only the original order is used. On any dyadic angle panel we may also test returns of $1$ through $2n$ powers. If the signed turn lies a positive distance from zero and below $2$ radians in absolute value, the supporting-line inequality above bounds the appropriate side by $(r^{-q}-\cos|\delta_q|)/\sin|\delta_q|$. Take the best bound in each direction and subtract their sum from $\pi/2$. This supplies $a$. If the minimum number of vertices already exceeds $n$, the panel is excluded directly.

Here is the modest sharpening of the far-angle price used on these panels. Let $y$ be the largest mismatch from the normal of the violated side of $\Pi_n$ and suppose $y\ge a$. The absolute mismatches of the other $n-1$ coordinates sum to at least $\pi-y$, since the product of the rotated angular ratios is $-1$. Normalize squared radii to mean one. Their reciprocal mean $Z$ is at most $(1+H^2)^2/(4H^2)$ by Kantorovich's inequality, which follows by averaging $s+H^2/s\le1+H^2$ for unnormalized squared radii $s\in[H^2,1]$ and applying AM–GM. By pairwise AM–GM the sum of inverse cross weights $1/(|x_i x_{P(i)}|)$ in the normalized scale is at most $nZ$. The omitted cross weight contributes at least $H^2$ to this inverse sum. Cauchy and $4\sin^2(u/2)\ge u^2\operatorname{sinc}^2(y/2)$ for $|u|\le y$ now bound the normalized squared move on the $n^2$ scale below by
$$
 4nH^2\sin^2(y/2)
  +\frac{\operatorname{sinc}^2(y/2)(\pi-y)^2}{(1+H^2)^2/(4H^2)-H^2/n}.
$$
Compare it to $2n^2(1-\Re(e^{-i\phi}\lambda))$ using $r\ge1-E$, the angular panel, and the alternative upper bound $\pi^2$ since the side is violated. For small-angle assignments the uncrossing lemma already bounds every individual score by the side. The nearest side normal suffices for the eigenvalue. The score for a far-angle assignment can equal the eigenvalue bound when using the local ray budget; strictness is addressed below.

**Strictness of the panel comparison.** The implemented budget upper-bounds the actual deficit strictly at interior points of a Farey sector: $r$ is strictly greater than the lower polygon radius and the cosine of the deviation from the nearest side normal is positive. Where the cap $\pi^2$ applies, $2n^2(1-\cos(\pi/n))<\pi^2$. Thus a passing far-angle assignment has score strictly below the proposed exterior eigenvalue. The small-angle assignments have score at most the polygon side, also strictly below the proposed eigenvalue. Averaging is impossible. Sector endpoints are already in $P_n$.

Run `python3 -I -S -B perimeter1457-replay.py` here. It verifies the four hand bounds and rebuilds the bounded integer check with assertions and overflow diagnostics. Job 721545efc4e24e0c tested all 3,194 original sector instances at orders 7–39 (3,095 passed). All 2,876 instances in 19–39 pass. For 18 this simple test leaves just $(d,e)=(2,17)$; for 17 it leaves two. These are limits of the short criterion. The code only needs the A2 geometry and the angular matching argument. No prior sector success ledger or stored coefficient table is read.
