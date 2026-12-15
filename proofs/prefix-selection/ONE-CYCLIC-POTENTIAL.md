# One cyclic potential for every side

Research proof for independent review, 15 December 2026. A short geometric theorem handles a regular grid of normal directions. A Fourier test extends it to nonuniform turning and gives an exact description of which interior marks it absorbs. Both work in every order. Sharpness refers to the specified classes and linear tests.

## A polygon that averages to a regular polygon

Let $K$ be a planar convex polygon with interior, $m\ge3$, $\omega=e^{2\pi i/m}$. Suppose every outward edge normal of $K$ belongs to one rotated copy of $\{1,\omega,\ldots,\omega^{m-1}\}$. Some directions may be absent and the edge lengths are arbitrary. If $\lambda K\subseteq K$, then $\lambda\in\Pi_m$.

Indeed set $L=\sum_{k=0}^{m-1}\omega^k K$ (Minkowski sum). Inclusion gives $\lambda L\subseteq L$. The edge normals of a Minkowski sum are the union of the edge normals of its summands: an exposed face of the sum is the sum of the exposed faces. Hence $L$ has precisely the $m$ directions in the grid, and it has rotational symmetry of order $m$. It is a centered regular $m$-gon. Applying the inclusion to a vertex yields $\lambda\in\Pi_m$. Conversely the regular polygon admits every multiplier in $\Pi_m$, by convex combinations of its rotations. The union of multiplier sets over this class is exactly $\Pi_m$. A polar version holds if the **vertex rays** instead lie on a regular $m$-grid and zero is interior: apply the same proof to $K^\circ$ and $\bar\lambda$. For example, every rectangle has its multiplier set in the square, irrespective of its aspect ratio or center.

For a row-stochastic eigenvector, take $K$ to be the convex hull of its coordinates. It satisfies $\lambda K\subseteq K$ row by row. The theorem covers arbitrary interior marks and their multiplicities. Whenever $m\le n$, it gives the ordinary PM conclusion at order $n$ for this class. For each $n\ge m$ the sharp region $\Pi_m$ is attained already by doubly stochastic matrices, using circulants on the regular $m$-gon and padding if necessary. The invariant polygon correspondence is classical; related literature includes [the 1990 paper on cyclic polygons and stochastic spectra](https://www.sciencedirect.com/science/article/pii/002437959090266F). The elementary averaging observation and deductions here carry no historical priority claim.

There is an exact form of the averaging calculation for any polygon. An original edge of length $l$ and normal argument $b$ contributes one orbit of equal edges of length $l$ to $L$. Therefore $L$ is the sum of centered regular $m$-gons with these edge lengths and normal orientations. The two polygons have the same edge vectors in angular order and the same rotation center. If each normal is within $\epsilon\le\pi/m$ of a common grid, write $s=\pi/m$ and $u=\cos(s-\epsilon)/\cos s$. Each summand is sandwiched between $u^{-1}$ and $u$ times a correspondingly scaled common regular polygon, by the regular polygon radial formula. Hence $\lambda\in u^2\Pi_m$. Exact equality of directions restores the sharp polygon. Pure invariant-hull arguments apply equally to stochastic matrices, which limits their use for arbitrary doubly stochastic witnesses.

## An exact test with the column constraints

Choose $m$ distinct labels of a vector $z$ and order their values $x_0,\ldots,x_{m-1}$ cyclically. The next equivalence holds for any chosen order. Set $f_i=\omega^i$, $C=\sum_i\bar f_i x_i\ne0$, and $\sigma_i=\arg C+(2i+1)\pi/m$, $s_i=e^{i\sigma_i}$. Use the real Euclidean dot product on the plane. Define column prices up to a common constant by
$$
     w_{j+1}-w_j=s_j\mathbin{\cdot}(x_{j+1}-x_j),\qquad \min_jw_j=0,\qquad
     h_j=s_j\mathbin{\cdot}x_j-w_j.                                  \tag{1}
$$
This is periodic, since $\sum_j\bar f_j(x_{j+1}-x_j)=(\omega-1)C$ and $e^{-i\arg C-i\pi/m}(\omega-1)C$ is purely imaginary. The full image
$$
  \left\{\frac{\sum_{i<m}\bar f_i(Az)_i}{C}: A\text{ doubly stochastic}\right\}
$$
is exactly $\Pi_m$ if and only if
$$
 \begin{aligned}
    s_j\mathbin{\cdot}x_l &\le h_j+w_l &&(\text{all head labels }j,l),\\
    s_j\mathbin{\cdot}t &\le h_j &&(\text{every remaining mark }t,\text{ all }j).           \tag{2}
 \end{aligned}
$$
Consequently an eigenvector meeting (2) forces $\lambda\in\Pi_m$. One recursion checks *every* side. The inset polygon $\bigcap_j\{t:s_j\cdot t\le h_j\}$ is exactly the admissible set for arbitrary tails whenever the first line holds.

To prove it, the two cyclic shifts $k,k+1$ attain the two endpoints of side $k$ under the displayed linear map. All shifts extend to full permutations, so their mixtures already give $\Pi_m$. In testing the upper bound for side $k$, the cost of assigning row $i$ to a target $y$ is $s_{i+k}\cdot y$. Only the head rows are read; any injection of these rows extends to a permutation. The assignment linear program has free row prices, nonnegative target prices, and a constraint that the two prices cover each edge cost. Conditions (1)–(2) give such prices, with both shifts tight and with each unused tail column priced at zero. Thus their common score is optimal. Conversely if this side is optimal at both shifts, complementary slackness forces tightness on both shifts in any optimal dual. Each tail column is unused by either shift and therefore has zero price. Subtracting the tight equations yields exactly (1). Normalizing the minimum head price to zero while adding the same constant to every row price preserves feasibility, the objective, and the zero tail prices. This proves necessity as well. Translation of all the marks leaves the normalized Fourier image invariant.

## A geometric class requiring no assignment solver

Let the chosen marks traverse the vertices of a strictly convex polygon counterclockwise. Let $b_j$ be the lifted argument of the outward normal to the edge $x_jx_{j+1}$. A single lower bound on each exterior angle suffices:
$$
                        b_{j+1}-b_j\ \ge\ \pi/m .                    \tag{3}
$$
Then the **first line of (2) always holds**. Side lengths are free. In particular with one label per vertex and no other marks this gives an exact regular polygon for the Fourier image. For arbitrary additional marks use the explicit inset in (2). For an equiangular head the prices are all zero and the inset equals the original hull.

Here is the sign argument. Put $l_j=|x_{j+1}-x_j|$ and $d_j=b_j-(2j+1)\pi/m$. The cyclic differences of $d_j$ are at least $-\pi/m$. Following the circle from a maximum to a minimum proves that the range of $d_j$ is at most $(m-1)\pi/m<\pi$. Telescoping as in (1) gives $2\sin(\pi/m)C=\sum_j l_j e^{id_j}$, so $C\ne0$ and its argument lies in this lifted interval. A second telescoping identity gives the stronger orientation we need. For $0\le t<m$ write $b=b_{j+t}-b_j$. Condition (3), used on both portions of the lap, gives $0\le b-\pi t/m\le\pi$. Hence
$$
 \cos(b-2\pi t/m)-\cos b
     =2\sin(b-\pi t/m)\sin(\pi t/m)\ge0 .
$$
Multiply by $l_{j+t}$ and sum. Closure of the original polygon makes $\sum l_{j+t}\cos b=0$. The other sum is $2\sin(\pi/m)|C|\cos(b_j-\sigma_j)$. Thus $|b_j-\sigma_j|\le\pi/2$ on the chosen lift. The angles $2b_k-\sigma_k$ are nondecreasing by (3) and advance by $2\pi$ per lap. For fixed $j$, start the column inequality at its equality column $j$. Its slack increments are
$$
 (s_k-s_j)\mathbin{\cdot}(x_{k+1}-x_k)
 =2l_k\sin((\sigma_k-\sigma_j)/2)\cos((2b_k-\sigma_k-\sigma_j)/2).
$$
During one positive lap the sine is nonnegative. The cosine starts at a nonnegative value and changes sign at most once to negative, since its lifted argument increases by $\pi$ and begins in $[-\pi/2,\pi/2]$. All slack increments sum to zero. Every partial sum is therefore nonnegative, proving (2). This proof also works under the weaker explicit requirements $|b_j-\sigma_j|\le\pi/2$ and $2b_j-\sigma_j$ nondecreasing.

The same proof allows coincident labels. If a geometric vertex $v$ represents $k_v$ of the $m$ head labels, it is sufficient that its exterior angle $\kappa_v$ satisfy $\kappa_v\ge\pi k_v/m$. Insert the $k_v-1$ zero-length edges there and interpolate their normal angles evenly between the adjoining nonzero edge normals. Each successive normal turn meets (3), all telescoping sums remain the same, and zero-length slack increments vanish. In measure terms, the discrete turning angle at every vertex must dominate $\pi$ times its fraction of the head labels. This statement also applies to a stochastic matrix with positive rational stationary masses $k_v/m$ on the vertices: split each state $v$ into $k_v$ copies and send each copy in its row to each target copy at the original transition probability divided by the target multiplicity. Stationarity gives unit column sums and the eigenvector lifts by repetition.

A quantitative sufficient tail condition follows for the same head. If $|b_j-\sigma_j|\le\epsilon\le\pi/2$, perimeter $P$ and diameter $D$, the increments in (1) imply $\max w\le(P/2)\sin\epsilon$ by equality of the total ascent and descent. The support of the hull in direction $s_j$ exceeds $s_j\cdot x_j$ by at most $2D\sin(\epsilon/2)$, since $x_j$ maximizes projection in direction $e^{ib_j}$. Thus the inset contains the part of the hull at Euclidean distance at least $2D\sin(\epsilon/2)+(P/2)\sin\epsilon$ from its complement. The exact inset can be substantially larger.

Convexity alone does not guarantee (2). Take $m=4$, the convex quadrilateral $0,1-i\epsilon,2-i\epsilon,3$ with $0<\epsilon<1$. Then $C=(-1+i)(2+\epsilon)$ and the four test normals are $-1,-i,1,i$. The cyclic side score is $2+\epsilon$. Assign the first and third rows to 0 and 3, and the other rows to the two intermediate points. The resulting score is 3. This explicitly locates a limit of the Fourier projection. It says nothing adverse about the eigenvalues of that configuration. For the simplification of ordinary PM the open question is how to select a head meeting (2), or to show that failures of the calibrated inequalities pay the radial or angular debit in a separate argument.
