# Two unequal Fourier rings and a quantitative plane exclusion

Private research note, independent of the order calculation.

Let $K$ be the convex hull of two centered regular rings, of respective orders $k\ge l\ge2$, radii $A,B$ and arbitrary initial phases. If $|\lambda|\le1$, $K\ne\{0\}$ and $\lambda K\subseteq K$, then

$$\lambda\in\Pi_k\cup\Pi_{2l}.$$

In particular the conclusion lies in the Perfect–Mirsky union for $n\ge k+l$. Repeated marks on a ring and extra zeros are harmless. This is a sufficient condition for containment of a selected eigenvalue. It does not assert equality with the hull spectrum of any particular group.

### A support lemma

Suppose a polygon in the closed disk of radius $B>0$ has at most $2l$ vertices and contains the $l$ regular marks at radius $B$. For every facet normal direction $\beta$ of $\Pi_{2l}$ there is a vertex $y$ with $|y|\ge B\cos x$, $x=\pi/(2l)$, such that

$$h_K(\arg y+\beta)\le |y|\cos x.$$

Rotate the marks to angles $4jx$. Reflect if necessary so $\beta=4tx+x$. First test all the given marks for $y$. If none works, in each gap a vertex at offset $0<\alpha_j<2x$ from its left endpoint has radius $R_j$ satisfying $R_j\cos(\alpha_j-x)>B\cos x$. Indeed the disk itself excludes all other directions for a strict improvement, and some vertex must achieve it. The vertex count leaves exactly one such extra vertex in each gap.

Choose $j$ maximizing $R_j\exp(\alpha_j\tan x)$ and take its extra vertex for $y$. In gap $j+t$, the extra vertex has projection at most $R_j\cos x$ by the tangent inequality for $\log\cos$ at $x$ and maximality. If its projection is nonpositive the comparison is immediate. The two endpoints also satisfy the bound, since

$$\cos(\alpha_j-x)\cos(\alpha_j+x)\le\cos^2x,\qquad
\cos(\alpha_j-x)\cos(3x-\alpha_j)\le\cos^2x.$$

These follow by the cosine product formula. Directions outside the gap cannot improve the larger endpoint projection, by the disk bound and angular distance. This proves the lemma.

### Dichotomy

For equal orders name the larger radius $B$. Zero radii reduce to a single ring. If any side of the $k$-ring supports $K$, then for each normal of $\Pi_k$ a choice of $k$-mark rotates it to that supporting direction. Testing its image gives $\lambda\in\Pi_k$. For $k=2$ the two transverse inequalities and $|\lambda|\le1$ give the segment.

Otherwise, for $k>l$, $B>A$ is necessary. A mark of radius at most $A$ can beat at most one $k$-side strictly. There are also at most $2l$ hull vertices since two consecutive hull vertices cannot be distinct $k$-marks alone. Their chord would have to support the entire $k$-polygon. Shared marks can be counted on the $l$ ring. The support lemma gives $\lambda\in\Pi_{2l}$, as desired.

### Stability and a linear constraint on a matrix of second moments

Suppose $\lambda$ violates a facet of each polygon by at least $\eta>0$. For a vector $u$ consisting of these rings and possibly zeros, and any row-stochastic $T$,

$$\|(T-\lambda I)u\|_\infty\ge\eta\cos x\max(A,B).$$

Indeed the $k$-side argument tests a mark of size $A$. If $A<B\cos x$ use the given $l$-marks directly, since the smaller ring cannot improve the relevant support. If the $k$-side argument is unavailable apply the lemma. The cases where one coefficient vanishes follow directly.

Take the complex span of two disjointly supported cycle harmonics of orders $k,l$, or of approximations to them with the same disjoint support and pointwise complex errors $\le3\cdot10^{-6}$ from unit harmonics on their cycles. For the orthogonal projection $P$ onto this span write $v=Pv+e$. Replace the harmonics in $Pv$ by their exact versions, keeping the coefficients, to get $u$. Put $M=\max(A,B)$. Then $\|Pv-u\|_\infty\le3\cdot10^{-6}M$ and $\|Pv\|_2\le\sqrt n(1+3\cdot10^{-6})M$. For a genuine eigenpair, $n\le15$ and $\eta\ge1/400$, the displayed residual bound and the row-sum norm give

$$\|(I-P)v\|_2\ge\|Pv\|_2/5000.$$

Consequently a valid necessary inequality on any positive mixture $X$ of such eigenvector outer products for the same panel and plane is

$$25\,000\,000\,\mathrm{tr}((I-P)X)\ge\mathrm{tr}(PX).$$

It cuts every nonzero positive matrix supported on the plane. This does not imply a rank-one characterization of all other feasible matrices.

### Local application and scope

The private desktop pilot dated 9 December has twelve rounded pairs, including the seven earlier ideal targets. I checked the following numbers by exact fractions, conditional on its two stored endpoint boxes enclosing the claimed affine segment. Each listed number is a lower bound in millionths on the common violated facet over both boxes and their convex hull. Orders are the actual harmonic orders (cycle length divided by its gcd with the frequency), sorted. A repeated polygon needs only one test.

| Target | Modes in source order | $k,l$ | Margin at $k$ | Margin at $2l$ |
|---|---|---|---:|---:|
| 11:C | 2,1 | 7,4 | 34167 | 11264 |
| 12:A | 2,1 | 7,4 | 46958 | 2514 |
| 12:A | 2,2 | 7,2 | 46958 | 9630 |
| 12:C | 2,1 | 4,4 | 52250 | 18806 |
| 13:C | 2,1 | 9,4 | 17871 | 15555 |
| 13:C | 3,1 | 4,3 | 41881 | 120834 |
| 14:C | 2,1 | 5,4 | 100964 | 15555 |
| 14:C | 3,1 | 10,4 | 35803 | 15555 |
| 14:C | 3,2 | 10,2 | 35803 | 41881 |
| 15:C | 3,1 | 11,4 | 10608 | 13207 |
| 15:D | 3,1 | 11,4 | 27621 | 13207 |
| 15:D | 3,2 | 11,2 | 27621 | 41881 |

The local checker reconstructs the omitted last coordinate by centering, divides by cycle length times $10^6$, and checks each real and imaginary component within $2\cdot10^{-6}$. It uses the alternating Machin expansion and cosine polynomial through degree 34 with total error below $10^{-18}$ per value. Pilot input SHA256 is `2c6ab9d67ecc135642f0aeaa4d0939efb7614f0ddd529bd673c7e2a8745f5096`. Initial target packet SHA256 is `3b266a39de674482e52c60370f2b57b8beb051616043972d8be1dc97aa42ffc0`. The external pilot data and local checker stay with the desktop study. No whole low-order chamber is claimed from this application.
