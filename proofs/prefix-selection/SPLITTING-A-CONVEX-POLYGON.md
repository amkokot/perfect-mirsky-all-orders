# A regular target for arbitrarily split, nonregular polygons

Private research proof for independent review, 15 December 2026. This argument combines the [cyclic potential](ONE-CYCLIC-POTENTIAL.md) with one limiting rotation and contraction. It gives a replacement **at the number of original vertices**, regardless of how many new coordinates are created. No finite sector verifier or general PM result is used.

## The theorem

Let $x_0,\ldots,x_{m-1}$ be a fixed convex $m$-gon in counterclockwise order, centered at its arithmetic mean zero, $m\ge4$. Suppose it is **not regular** and every exterior turn is strictly greater than $\pi/m$ (half the mean turn). There exists $\epsilon>0$ depending only on this polygon with the following property.

Split each vertex into any positive number of marks. Each mark in group $j$ may be anywhere within $\epsilon$ of $x_j$, and the fraction of labels in group $j$ may differ from $1/m$ by at most $\epsilon$. A common recentering after these operations is allowed. If the resulting vector is an eigenvector of a doubly stochastic matrix with $|\lambda|<1$, then

* for even $m$, $\lambda\in\operatorname{int}\Pi_m$;
* for odd $m$, $\lambda\in\operatorname{int}\Pi_m\cup\operatorname{int}\Pi_{m-1}$. The second polygon is needed in this proof only when the original vertices are an affine image of a regular polygon.

Consequently $\lambda$ has a doubly stochastic realization on at most $m$ states, by a mixture of at most three powers of one cycle. If there are more than $m$ labels this strictly reduces the order. The result holds also for stochastic matrices with positive stationary weights, measuring the group fractions by stationary mass. The small radius is existential. The theorem covers independent planar changes at all vertices, repetitions, interior coordinates close to their original vertices, and unequal group sizes. For example **every fixed nonsquare rectangle** has such a neighborhood with target the square, irrespective of its aspect ratio.

**Sharp exception at the regular shape.** Within this strict-turn class the regular polygon is the only shape where such a neighborhood with target $P_m$ fails. Its least uniform replacement dimension is exactly **$2m$**, even allowing arbitrary doubly stochastic realizations. A single $\Pi_{2m}$ suffices. The obstruction persists for positive doubly stochastic matrices with exactly equal group sizes, fixed group means and distinct marks. A separate version uses identical copies within each group and allows the group sizes to vary. The two upper bounds and the lower bound use elementary arguments. The dimension lower bound uses the project's local long-root lemma, recalled at the end. There is no dependency on the general PM result or any finite sector check.

## 1. Exact contact on the unsplit polygon

Write $\omega=e^{2\pi i/m}$, $C=\sum_j\omega^{-j}x_j$. Recall why the cyclic potential gives a strict assignment certificate. Let $b_j$ be the lifted argument of the outer normal to edge $j$, $l_j$ its length, $d_j=b_j-(2j+1)\pi/m$. The differences of $d_j$ exceed $-\pi/m$, so its range is less than $\pi$ by following the circle from maximum to minimum. Telescoping gives
$$
          2\sin(\pi/m) C=\sum l_j e^{id_j}.
$$
Thus $C\ne0$ and its argument lies in this lifted range. Set $\sigma_j=\arg C+(2j+1)\pi/m$ and $s_j=e^{i\sigma_j}$. Define periodic column prices by
$$
          w_{j+1}-w_j=s_j\cdot(x_{j+1}-x_j),\qquad
          h_j=s_j\cdot x_j-w_j .
$$
The sum of increments is zero by the same Fourier identity. For $0<t<m$ put $b=b_{j+t}-b_j$. The strict turn bound on both parts of the lap gives $0<b-\pi t/m<\pi$, so $\cos(b-2\pi t/m)>\cos b$. Multiply by $l_{j+t}$ and sum. Closure of the edges makes the unshifted cosine sum zero, hence $|b_j-\sigma_j|<\pi/2$.

For fixed row $j$, the increment of the slack $h_j+w_k-s_j\cdot x_k$ from $k$ to $k+1$ equals
$$
 2l_k\sin((\sigma_k-\sigma_j)/2)\cos((2b_k-\sigma_k-\sigma_j)/2).
$$
It is zero at $k=j$. The cosine argument increases strictly through a length of $\pi$ over the whole lap, starting in $(-\pi/2,\pi/2)$. The remaining increments sum to zero and change sign just once from positive to negative (with at most one zero). Thus every slack is **strictly positive except at columns $j,j+1$**.

Let $B$ be doubly stochastic with $Bx=\mu x$. On side $a$, test row $j$ by $s_{j+a}$. Summing the slacks yields $|C|[\cos(\pi/m)-\Re(e^{-i(2a+1)\pi/m}\mu)]\ge0$. This puts $\mu$ in $\Pi_m$. Equality forces each row onto $j+a,j+a+1$. Column balance makes the mixing weight constant around the circle. Therefore, with $(Sx)_j=x_{j+1}$,
$$
        B=(1-t)S^a+tS^{a+1},\qquad
        \mu=(1-t)\omega^a+t\omega^{a+1}.                           \tag{1}
$$
This identifies the realizing matrix itself in the unsplit case.

For $0<t<1$, a Fourier frequency $p$ present in $x$ must have
$$
        |(1-t)+t\omega^p|=|(1-t)+t\omega|.
$$
Hence $p=\pm1\pmod m$. If the negative frequency is present, its eigenvalue is $\bar\mu$, so $\mu$ is real. If only frequency $1$ is present, the polygon is regular. For the nonregular polygon the only possible contact in an open side is therefore the middle of the negative vertical side for odd $m$, namely $-\cos(\pi/m)$. The marks must be $A\omega^j+B\omega^{-j}$ for two constants, the centered affine images stated above. Conversely on that side the equal mixture of the two shifts realizes this real value on every such vector. For odd $m\ge5$ it is strictly inside $\Pi_{m-1}$ since $m-1$ is even. In particular **neither side incident to 1 can have open-side contact** for a nonregular polygon.

## 2. A transfer lemma for splitting, including the unit vertices

Suppose the conclusion fails along a sequence with perturbations and mass discrepancies tending to zero. Write $p_i$ for the stationary mass of label $i$, and $G_j$ for group $j$. For doubly stochastic matrices take $p_i=1/n$. The marked vectors converge uniformly within each group to $x_j$, since any recentering error tends to zero. Pass to a subsequence on which the eigenvalues converge to $\mu$ and all $m^2$ group totals $\sum_{i\in G_j,l\in G_k}p_i A_{il}$ converge. Limit row and column sums are $1/m$. Multiplying the limit totals by $m$ gives a doubly stochastic $B$ with $Bx=\mu x$, by summing the group eigen-equations. If $|\mu|<1$, Section 1 puts it in the desired open set, a contradiction.

It remains to control convergence to unit roots. The following geometric observation bypasses the matrix entries entirely in this step.

### The limiting spiral lemma

Let $K_n$ be any convex hulls converging in Hausdorff distance to a polygon $K$ with exactly $m$ vertices and zero in its interior. Suppose $\lambda_n K_n\subseteq K_n$, $|\lambda_n|<1$, $\lambda_n\to\mu$, $|\mu|=1$. Then eventually
$$
 \lambda_n\in\operatorname{int}\Pi_m\quad\text{if }K\text{ is not regular},
 \qquad \lambda_n\in\operatorname{int}\Pi_{2m}\quad\text{always}.   \tag{2}
$$
In fact the first conclusion also holds for a regular shape translated off the origin. No assumption on stationary mass, on the number of approximating vertices, or on their turns occurs in this lemma.

Indeed $\mu K\subseteq K$ is equality by area. The rotation permutes the cyclically ordered vertices by a shift, so $\mu^m=1$. Pass to any convergent subsequence of the unit directions
$$
          (1-\lambda_n^m)/|1-\lambda_n^m|\ \longrightarrow\ D.
$$
Write $D=a-ib$, $a\ge0$, reflecting if necessary to have $b\ge0$. Raising $\lambda_n^m$ to $\lfloor s/|1-\lambda_n^m|\rfloor$ for each fixed $s\ge0$ and passing to the limit gives
$$
                       e^{-sD}K\subseteq K\qquad(s\ge0).
$$
If $b=0$ the inward direction is strict. Otherwise the logarithmic radial function $F$ of $K$ satisfies $F(\theta+sb)\ge F(\theta)-sa$. Thus its forward derivative is at least $-a/b$. Put $\eta=\arctan(a/b)$. On a side the derivative is $\tan(\theta-\nu)$ for the outward normal angle $\nu$. Across an angular gap $w_j$ between vertices, the log-radius increment is at least $\log\cos\eta-\log\cos(w_j-\eta)$, with equality only if the initial angle relative to the normal is $-\eta$. All arguments lie strictly between $-\pi/2$ and $\pi/2$. By strict convexity of $-\log\cos$ and summing,
$$
      0\ge m\,[\log\cos\eta-\log\cos(2\pi/m-\eta)] .
$$
Hence $\eta\ge\pi/m$. Equality forces every $w_j=2\pi/m$ and every increment zero, which is exactly a centered regular polygon. Thus the inward direction lies in the closed cone at 1 for $\Pi_m$, strictly inside for any other shape. The closed cone is itself strictly inside the cone of $\Pi_{2m}$ away from zero. Finally
$$
       \frac{1-\lambda_n/\mu}{|1-\lambda_n^m|}
          \longrightarrow D/m ,
$$
by the geometric sum. Rotation by $\mu$ preserves both polygons. Strict inward direction implies eventual strict inclusion, since all other sides are slack at that vertex. Extracting a limiting direction from any putative failing subsequence proves (2).

Applying (2) to the split hulls completes the proof of the theorem.

## 3. What is shared across orders

The nonregular transfer principle now needs just one input about the exact configuration: its nonunit multipliers must lie strictly inside the desired open set containing $\operatorname{int}\Pi_m$. The near-unit step is automatic, even for row-stochastic matrices and highly unbalanced populations. The strict exterior-turn hypothesis enters only to check the nonunit input by the Fourier certificate. For the regular shape, all nonunit limiting multipliers lie in $\Pi_m$ by hull inclusion, hence strictly in $\Pi_{2m}$. The spiral lemma handles the unit limit. This proves the regular upper bound even without balance whenever the hull converges to the centered regular shape.

An alternative algebraic proof of the near-unit step explains its relation to a cut. Let $F_{il}=p_i(A^m)_{il}$ for stationary masses $p_i$ in the split problem. In each group $G_j$ one has
$$
 (1-\lambda^m)\sum_{i\in G_j}p_i z_i
 =\sum_{i\notin G_j,l\in G_j} F_{il} z_l
  -\sum_{i\in G_j,l\notin G_j} F_{il} z_l .
$$
All internal terms cancel. With limiting group masses $1/m$, divide by the total mass $f$ crossing between groups. Near a unit limit some group sum is bounded away from zero, so $f>0$ and $(1-\lambda^m)/f$ is bounded. Passing to a subsequence gives $D_*x_j/m=\sum_k L_{jk}(x_j-x_k)$, where $L$ is the limiting normalized off-diagonal circulation of mass one. The error after division is at most twice the largest within-group perturbation. Taking the real inner product with $x$ gives $(\Re D_*)\sum_j|x_j|^2/m=\frac12\sum_{jk}L_{jk}|x_j-x_k|^2>0$. Hence $I+sm(L-\operatorname{diag}(L\mathbf1))$ is doubly stochastic for small $s>0$ and realizes $1-sD_*$ on the original marks. Section 1 excludes contact on the two initial sides. This gives the same strict inward direction. The spiral proof is shorter and applies to moving polygons with no prescribed groups.

The [separated-vertices argument](SEPARATED-HULL-VERTICES.md) gives a quantitative target $P_{2h}$ for arbitrary limiting geometry. The [four-state family](OPEN-FOUR-STATE-REPLACEMENT.md) permits additional marks well away from every retained vertex.

## 4. Why the regular case really is exceptional

Take the unit regular polygon $x_j=\omega^j$. The [local long-root lemma (D1)](../optimal-ds-realization-doubling.md) gives a disk about $\omega$ in which all doubly stochastic eigenvalues of order $2m-1$ lie in $\Pi_m$. Fix $t>0$ small enough that
$$
          \lambda_0=(1-t)\omega+t\omega^2
$$
is nonreal and strictly inside this disk. Consider the row-stochastic matrix with row $i$ jumping by 1 or 2 with respective probabilities $1-t_i,t_i$, where $t_i=t+v\cos(2\pi i/m)$. The simple eigenvalue at $v=0$ continues with eigenvector tending to $x$. The [two-mode calculation](EXACT-COMMON-BOUNDARY.md) gives, with $a=\pi/m$ and $\lambda_2=(1-t)\omega^2+t\omega^4$,
$$
 \Re\left(e^{-3ia}(\lambda_v-\lambda_0)\right)
 =v^2\frac{\sin a\sin(2a)}{|\lambda_0-\lambda_2|^2}
 (1-t)(\cos(2a)-\cos(4a))+O(v^3)>0
$$
for sufficiently small nonzero $v$. Thus $\lambda_v$ lies in the disk and outside $\Pi_m$. By (D1) it is outside $D_{2m-1}$, and still has modulus below one by continuity. Padding excludes every smaller doubly stochastic realization as well. The matrices are irreducible since jump 1 is positive. Their unique positive stationary laws tend to the uniform law.

To obtain actual finite **doubly stochastic** examples, for each such $v$ approximate the individual probabilities $t_i$ by rationals closely enough to retain the strict exclusion, simplicity and nonunit modulus, and choose approximation errors tending to zero. The resulting stationary law is rational by the linear stationary equations. Write it as $(n_j/N)_j$ with integers $n_j>0$. Replace state $i$ by $n_i$ copies, sending every copy to every copy of $j$ with probability $B_{ij}/n_j$ for the rational stochastic matrix $B$. Stationarity gives unit column sums and the eigenvector lifts by repetition. The group fractions converge to $1/m$ and the group values converge to $\omega^j$. This violates the proposed neighborhood inclusion even for target $D_{2m-1}$. 

**Restore exact balance and fixed means.** Write $y_j$ for the lifted value of type $j$ and $p_j=n_j/N$ for its mass. Take $m$ disjoint copies of the lifted matrix. On copy $a$ use the same eigenvector multiplied by $\omega^a$, and put its type $j$ in group $j+a\pmod m$. Every group now contains exactly $N$ labels. Its mean at group $b$ is
$$
     \sum_j p_j\omega^{b-j}y_j=\omega^b F,\qquad
                  F=\sum_j p_j\omega^{-j}y_j\ \longrightarrow\ 1 .
$$
Divide the entire eigenvector by $F$. This fixes all group means exactly and keeps every label arbitrarily close to its prescribed vertex. The common eigenvalue remains strictly outside $D_{2m-1}$, which is compact. The vector has zero mean. Mixing the block matrix with a sufficiently small positive amount of the uniform matrix therefore just multiplies this eigenvalue by a factor slightly below one. Since the exclusion is open, it survives, giving a positive doubly stochastic example. The permissible amount may tend to zero.

One can also make **all individual coordinates distinct** while keeping the means fixed. For the positive matrix $A$ just obtained, write $V$ for the two real columns of the centered eigenvector and choose a nearby $V'$ with the same group means and all rows distinct. The real columns have rank two since the multiplier is nonreal. The real matrix
$$
       L=I+(V'-V)(V^TV)^{-1}V^T
$$
takes $V$ to $V'$, fixes the constant column and preserves the constant row. It is invertible for sufficiently small changes. Hence $LAL^{-1}$ is doubly stochastic and still strictly positive by continuity, with the same multiplier at $V'$. Within each group, arbitrarily small distinct perturbations of zero sum exist. This removes any dependence of the obstruction on repeated coordinates or reducibility.

The upper bound in Section 3 now shows that the obstruction **requires exactly $2m$ states**.

The example can also have minimum stochastic order exactly $m$. Shrink the disk first and then take $t$ small enough, so the entire disk used in the argument misses the compact stochastic region of order $m-1$. This is possible since following positive transitions from a maximum-modulus entry forces any unit eigenvalue of that order to be a root of order at most $m-1$. The rational modulated matrix realizes the eigenvalue at order $m$. To keep that property through the positivity step, mix this matrix with its stationary rank-one matrix by the same small amount used in the lifted matrix. The stationary mean of its eigenvector is zero, so both eigenvalues contract by exactly the same factor.

### Short proof of the local input

For completeness, here is the [project's long-root argument](../optimal-ds-realization-doubling.md) specialized to the dimension we need. If matrices of order $2m-1$ had eigenvalues outside $\Pi_m$ approaching $\omega$, pass to a limiting matrix and a unit eigenvector $v$ at $\omega$. In any permutation decomposition of the limit every positive-weight permutation sends $v$ to $\omega v$, by strict convexity of the unit ball. Each such permutation has a single cycle of length $m$ supporting this eigenvalue. Thus $v$ consists of the normalized regular marking on that cycle and zeros elsewhere. The limit reduces the line through $v$, and the complementary restriction has no eigenvalue $\omega$, by the same argument and the one-dimensional eigenspace of the chosen permutation.

For either incident normal and any permutation $Q$, $v^*Qv$ is an average of $m$ roots or zeros. Equality on that side forces all arrivals in the cycle and only adjacent jumps. The column constraint forces a single shift throughout. Every such tight permutation reduces the line. In the approaching matrices let $p$ be the total weight of nontight permutations. The diagonal scalar on the line has side slack at least $cp$ for a fixed $c>0$ by finiteness, and both off-diagonal blocks have norm at most $p$. Here $p\to0$ since the scalar approaches $\omega$. The complementary resolvent is uniformly bounded, so the Schur complement changes the scalar by at most $O(p^2)$. This proves both incident inequalities eventually. All other sides are strict by continuity, giving the contradiction.
