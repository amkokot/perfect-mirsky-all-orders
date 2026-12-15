# A fixed proportion of the stochastic-to-polygon gap is forbidden

Research proof for review, 15 December 2026.

**Theorem.** In a given direction write $R_n,D_n,P_n$ for the outer radii of the stochastic eigenvalue region, the doubly stochastic eigenvalue region and the union of regular root polygons, respectively. For every $n\ge4$ and every direction,
$$
        R_n-D_n\ \ge\ c_n (R_n-P_n),\qquad
        c_n=\frac{1}{2(1+600n^2/H_0^3)},\qquad H_0=e^{-2\pi}/\sqrt{2}.       \tag{1}
$$
The coefficient is deliberately conservative. It is independent of the direction, the eigenvector, multiplicities, separation of faces, and mixing of the original matrix. The inequality is meaningful also as the two outer boundaries approach a common root. The [exact classification](EXACT-COMMON-BOUNDARY.md) identifies precisely where the right side vanishes. This theorem leaves a strip between its upper bound and $P_n$. No ordinary PM or HJL conclusion is assumed in the proof.

The geometric step uses cyclic sorting separately in each Birkhoff draw. Its cost is proportional to the *actual* depth of the worst assigned point in that draw. Averaging this linear cost removes the smallest-positive-face-margin denominator in the [fixed-ray bound](FROM-NEAR-CONTACT-TO-A-POLYGON.md).

## 1. Cyclic sorting on the boundary of a convex polygon

Let a convex polygon $K$ contain the centered disk of radius $H>0$ and lie in the unit disk. Let $u_1,\ldots,u_m$ be points of its boundary in cyclic order about zero, repeated labels allowed. Let $v_i=\mu u_i$ also belong to its boundary for a nonzero complex $\mu$. Choose unit outward normals $n_i$ at $v_i$ in cyclic order; use the same choice at a repeated location. Write $h_K(n)=\max_{x\in K} n\cdot x$, so $H\le h_K(n)\le1$. For any permutation $P$ of these labels put
$$
   e(P)=\max_i \bigl(1-n_i\cdot u_{P(i)}/h_K(n_i)\bigr).
$$
There is a cyclic shift $S^{j(P)}$ such that the complex scalar
$$
   Z_P=\sum_i\bar v_i\bigl((S^{j(P)}u)_i-u_{P(i)}\bigr)
$$
satisfies
$$
   \Re Z_P\ge-96m^2 e(P)/H,\qquad |\Im Z_P|\le96m^2 e(P)/H.          \tag{2}
$$
The conclusion at $e(P)=0$ says the scalar is real and nonnegative. It gives the essential spectral consequence of ordered contact without constructing a positive semidefinite factor.

**Monotone caps.** First suppose $0<e=e(P)\le1/4$. For each normal $n$ take the closed arc of $\partial K$ where $n\cdot x\ge(1-e)h_K(n)$. This arc contains the support point and its angular width about zero is strictly less than $\pi$. Its entrance and exit move weakly counterclockwise as $n$ rotates counterclockwise. To verify this last fact, let $t$ be $n$ turned by $+\pi/2$ and let $x_-,x_+$ be the two intersections of the cutting line with the boundary, ordered by increasing $t$-coordinate. The line supports the smaller polygon $(1-e)K$ at a point $w$ strictly between them. Away from the finitely many change angles, differentiate $n\cdot x_\pm=(1-e)h_K(n)$ in the normal angle. For the counterclockwise unit tangent $T$ at the intersection the arclength derivative satisfies
$$
        (n\cdot T)\,s'_\pm=t\cdot(w-x_\pm).
$$
At entry the factors are positive and at exit they are negative. The intersections are continuous through a change angle because the cutting line passes through the interior of $K$. This proves monotonicity on continuous lifts of boundary angle. The entrance and exit label indices, with endpoints included and all coincident copies kept, are therefore nondecreasing. These lifts surround the corresponding lifted target angle $\arg u_i+\arg\mu$.

**Uncrossing one inversion.** Periodically extend the indices and angles, $u_{i+m}=u_i$ with an extra full turn. Lift $P(i)$ uniquely to an index $p_i$ in the permitted arc about $v_i$, and set $p_{i+m}=p_i+m$. If $p_i>p_{i+1}$, interchange these destinations and all their periodic copies. Both assignments stay permitted: the overlap of the two arcs contains the whole source interval from $b=u_{p_{i+1}}$ to $a=u_{p_i}$. Its orientation is counterclockwise on the lift. The change in the complex score is
$$
            \overline{(v_{i+1}-v_i)}(a-b).                           \tag{3}
$$
Its imaginary part in absolute value and its negative real part are each bounded by $24e/H$. If $d=|a-b|\le8e/H$, the bound follows from $|v_{i+1}-v_i|\le2$. Otherwise let $E=(a-b)/d$, let $N$ be $E$ rotated clockwise by $\pi/2$ and put $q=e/d<H/8$.

For either row normal $n$, $|n\cdot E|\le q$ because both sources lie in its cap. With $t$ the counterclockwise tangent to $n$, the order of $b,a$ in that cap gives
$$
 (n\cdot b)t\cdot(a-b)\ge (t\cdot b)n\cdot(a-b)
$$
by the sign of their determinant, since the lifted angular difference lies in $[0,\pi)$. Hence $t\cdot E\ge-q/[(1-e)H]$. As $|t\cdot E|\ge\sqrt{1-q^2}$, its sign is positive. Consequently $|n-N|\le2q$ for both normals. Every point in either cap has $N$-coordinate at least $(1-e)H-2q\ge H/2$. For each corresponding target $v$, $|N\cdot(v-b)|\le e+4q$, using $0\le n\cdot(v-b)\le e$ and $|v-b|\le2$. In particular
$$
 d\,|N\cdot(v_{i+1}-v_i)|\le d(2e+8q)\le12e .
$$
The union of the two lifted caps is connected since they overlap. It stays in the same open $N$-semicircle. The ordered targets there satisfy the same determinant inequality with $(N,E)$ in place of $(n,t)$, so
$$
 E\cdot(v_{i+1}-v_i)\ge-2|N\cdot(v_{i+1}-v_i)|/H .
$$
These two bounds prove the assertions about (3).

**Termination.** With $0\le\arg\mu<2\pi$, each assigned source angle differs by less than $\pi$ from its lifted target. Thus $|p_i-i|\le2m$, also with ties. Count inverted pairs $(i,j)$, $i<j$, $p_i>p_j$, modulo simultaneous translation by $m$. There are at most $4m^2$: it suffices to take $1\le i\le m$ and $j<i+4m$. An adjacent swap removes exactly one such pair. The number comparing its two positions to a disjoint position is unchanged, and the number comparing two disjoint translated copies of the swapped pair is unchanged as well. If there are no adjacent inversions, the lifted permutation is strictly increasing with $p_{i+m}=p_i+m$; hence $p_i=i+k$. Summing (3) proves (2). For $m=1$ the shift is the identity. When $e=0$, apply the positive-depth proof at any decreasing sequence of depths; one of the finitely many shifts occurs infinitely often. For $e>1/4$, any shift satisfies (2) by $|Z_P|\le2m$.

## 2. Pay the sorting cost from the original eigen-equation

Use the positive convex Perron gauge on the nonzero mark rays from the [contact proof](CONTACT-ON-THE-STOCHASTIC-BOUNDARY.md). Its unit ball $K$ has circumradius one and contains a centered disk of radius $H$. For a doubly stochastic eigenpair at $\lambda=r e^{i\theta}$ write $\mu=e^{i\theta}/s$, $r_*=|\mu|$, $\kappa=1-r/r_*$; then $r\le r_*\le R_n$. Order the heights $h_i=f(z_i)$ decreasingly after scaling their maximum to one. The normalized marks $u_i=z_i/h_i$ and $v_i=\mu u_i$ are on $\partial K$ at positive heights; define $u_i=0$ at height zero. The following two estimates from the fixed-ray proof use $L_m=\sum_{i\le m}h_i$, $T=\{1,\ldots,m\}$:
$$
\begin{split}
 R_m+\sum_{i\in T,j} A_{ij}h_j(1-l_i(u_j))&=\kappa L_m,\qquad
      R_m\ge g\Pr(P\text{ breaks }T),\\
     |(Au)_i-v_i|&\le\kappa+2\kappa L_m/h_m\quad(i\in T).
\end{split}                                                         \tag{4}
$$
Here $l_i(x)=n_i\cdot x/h_K(n_i)$, $g=h_m-h_{m+1}>0$ or $g=\infty$ at full rank. The pointwise estimate follows by charging the upward and downward jump of row $i$ to the two adjacent prefix deficits. Choose $T$ with $h_m\ge1/2$ and $g\ge1/(2n)$ using the longest interval between distinct heights in $[1/2,1]$ as in the fixed-ray proof.

Reorder the selected labels cyclically for the sorting step. On a Birkhoff draw preserving $T$, use (2) and its selected cyclic shift. Its depth $e(P)$ is at most the sum of its individual nonnegative costs. Therefore
$$
 \mathbb E[1_{\{T\mathrm{\ preserved}\}} e(P)]\le(\kappa L_m-R_m)/h_m .
$$
On a draw breaking $T$ choose any shift on $T$; the magnitude of the total score change from its actual arrivals (possibly outside $T$) is at most $2m$. Let $C$ be the average of all the selected shifts. The real part of $\sum_{i\in T}\bar v_i((Cu_T)_i-(Au)_i)$ is at least $-B$, and its imaginary part has absolute value at most $B$, where
$$
     B=\frac{96m^2(\kappa L_m-R_m)}{Hh_m}+\frac{2m R_m}{g}.           \tag{5}
$$
Both terms are zero when their event is empty. This is the reason no lower bound on a positive face margin occurs in (1).

Set $c=\langle u_T,Cu_T\rangle/\|u_T\|^2$. The circulant $C$ is an average of cyclic shifts, so $c\in\Pi_m$. Equations (4)–(5) imply
$$
   \Re(\bar\mu c)\ge r_*^2-A,\quad |\Im(\bar\mu c)|\le A,\qquad
   A=B/(mH^2)+r_*(\kappa+2\kappa L_m/h_m)/H .
$$
Here $\|u_T\|^2\ge mH^2$ and $|v_i|=r_*|u_i|$. The distance from $\mu$ to $[0,c]$ is at most $\sqrt2 A/r_*$: in the coordinates along $\mu$ and perpendicular to it, shorten $c$ if its parallel projection exceeds $r_*$; otherwise keep $c$. The interval belongs to $P_n$ for $n\ge2$, including the singleton case $c=1$. Since $L_m\le m\le n$, $H,r_*\le1$, (5) gives the convenient uniform estimate
$$
       \operatorname{dist}(\mu,P_n)\le
             \frac{300 n^2}{r_* H^3}\,(1-r/r_*).                     \tag{6}
$$
Here and in distance notation $P_n$ denotes the set, rather than its directional radius. For $n\ge4$ the same conclusion applies to the actual eigenvalue with the corresponding radial contraction of $[0,c]$. Constants in (5) retain the actual prefix and may be preferable to (6).

## 3. Remove the dependence on the marked polygon

Only a witness above the polygon radius matters. It satisfies $r_*\ge r\ge P_n\ge1/\sqrt2$ because $\Pi_4$ is available. The Perron polygon is invariant under multiplication by $\mu$. Starting at a unit vertex, use the orbit to bound its disk radius. Reflect to put $\phi=|\arg\mu|\in(0,\pi)$ and set $a=\min(\phi,\pi-\phi)$. The square gives $-\log r_*\le\log(\cos a+\sin a)\le a$.

If $a\le\pi/4$, the even iterates have angular step $\pm2a$. For $0\le j\le\lceil\pi/a\rceil-1$ their largest angular gap is at most $2a$, and $r_*^{2j}\ge e^{-2\pi}$. Projecting in each direction shows $H\ge e^{-2\pi}\cos a\ge H_0$. If $a\ge\pi/4$, use the ordinary iterates $0\le j\le\lceil2\pi/\phi\rceil-1\le7$. Their gaps are at most $\phi\le3\pi/4$, so $H\ge2^{-7/2}\cos(3\pi/8)>H_0$. Thus the lower bound is uniform even near a real direction. In practice any stronger orbit or support estimate can replace $H_0$.

Finally take a maximal doubly stochastic witness on the ray. If $D_n=P_n$ the assertion follows immediately. Otherwise write $G=R_n-D_n$. Then $R_n-r_*\le G$ and $1-r/r_*\le G/r_*$. A supporting side of each $\Pi_j$, $j\ge3$, at its radial point has normal projection of the unit ray at least $\cos(\pi/j)\ge1/2$. The smaller polygons with $j=1,2$ are redundant in $P_n$ for $n\ge4$. Hence
$$
 (R_n-P_n)/2\le\operatorname{dist}(R_n e^{i\theta},P_n)
       \le G+300n^2G/(r_*^2 H^3)\le(1+600n^2/H_0^3)G .
$$
This is (1). Real directions have zero gap. In particular (1) is a uniform analytic estimate on the entire unresolved strip of the general comparison. The present coefficient is too small to substitute for the final small-order exclusion checks. Improving the cost of a long sequence of near-flat swaps, or using the signed contributions in (5), offers a concrete place to sharpen it.

## Why a draw can have a first-order area error

The bound on the imaginary part in (2) cannot generally be replaced by a higher power of the cap depth. For a small positive $d$ take the four counterclockwise marks
$$
 (-a,-b),\quad (0,-b-d),\quad (a,-b),\quad (0,4/5),\qquad a=3/5,\ b=2/5 .
$$
Use their convex hull and $v_i=u_i$. The inradius stays bounded below as $d\to0$. Send $1\to2\to3\to1$ and fix the fourth label. At the first vertex take the normal to the first bottom side; at the second and third take the normal to the next bottom side. The normalized depth is $2d/(b+d)$, all of it incurred by the assignment $3\to1$. The imaginary score is twice the oriented area of the thin triangle, namely $2ad$. Shifts by zero and two have zero imaginary score; the other two give opposite signed double areas of the whole quadrilateral, bounded away from zero. Even the best shift therefore incurs imaginary error $2ad$ for small $d$. This example concerns a single sorting step, not sharpness of the spectral constant in (1).
