# The exact common boundary of the stochastic and doubly stochastic eigenvalue regions

Research proof for review, 15 December 2026. Write $\Theta_n$ and $D_n$ for the sets of single eigenvalues of real stochastic and doubly stochastic matrices of order $n$, respectively. Let $\omega_m=e^{2\pi i/m}$ and let $\Pi_m$ be the filled polygon of its powers.

**Theorem.** For every $n\ge4$, the points of $D_n$ on the outer radial boundary of $\Theta_n$ are precisely

1. the roots of unity of order at most $n$, and
2. the two closed segments $[1,\omega_n]$ and $[1,\bar\omega_n]$.

At any open point of either segment every stochastic realizer is permutation-similar to a lazy directed $n$-cycle. In particular every other open nonreal stochastic boundary arc is strictly separated from $D_n$ pointwise. This theorem concerns all doubly stochastic matrices, including order five. Its proof uses neither ordinary PM nor a finite certificate.

The [circular contact theorem](CONTACT-ON-THE-STOCHASTIC-BOUNDARY.md) reduces the common boundary to the outer stochastic points in $P_n=\bigcup_{m\le n}\Pi_m$. The two perturbations below identify those points without computing a Karpelevič arc. They explain the role of the column sums: on two consecutive cyclic jumps they force one common mixing parameter. Releasing the column sums permits a modulation which moves the stochastic eigenvalue strictly outward.

## 1. Modulate a single Fourier mode

On an open side of $\Pi_m$, let $m\ge4$, $0<t<1$, $Sx(i)=x(i+1)$ on cyclic labels, and set
$$
 C=(1-t)S^j+tS^{j+1},\quad \lambda=(1-t)\omega^j+t\omega^{j+1},\quad
 h=\pi/m,\quad \phi=(2j+1)h,\quad \omega=\omega_m .
$$
Assume $\lambda$ nonreal. The Fourier vectors $x_k(i)=\omega^{ki}$ have eigenvalues $\lambda_k=(1-t)\omega^{jk}+t\omega^{(j+1)k}$. The first eigenvalue $\lambda_1=\lambda$ is simple: its squared modulus is $1-4t(1-t)\sin^2 h$, and equality of moduli occurs only for $k=1,m-1$, which give conjugate distinct values.

Replace the common parameter in row $i$ by $t+\varepsilon\cos(2\pi i/m)$. For small real $\varepsilon$ these are stochastic matrices. Their perturbation operator sends $x_k$ to $b_k(x_{k-1}+x_{k+1})/2$, where $b_k=\omega^{(j+1)k}-\omega^{jk}$. The linear eigenvalue coefficient vanishes. In second order the path $1\to0\to1$ gives zero because $b_0=0$; only $1\to2\to1$ remains. Thus the continued eigenvalue is
$$
  \lambda(t,\varepsilon)=\lambda+\varepsilon^2\frac{b_1b_2}{4(\lambda-\lambda_2)}+O(\varepsilon^3).          \tag{1}
$$
This follows directly by solving the first-order eigenvector equation in the other Fourier modes and inserting it into the second-order equation on mode one.

The outward side normal is $e^{i\phi}$. Projecting the coefficient in (1) onto it gives
$$
 \frac{\sin h\sin(2h)}{|\lambda-\lambda_2|^2}
 \left(\cos(2h)-(1-t)\cos(2(j+1)h)-t\cos(2jh)\right).                \tag{2}
$$
Indeed $b_1=2i e^{i\phi}\sin h$, $b_2=2i e^{2i\phi}\sin(2h)$ and $\Re(e^{-2i\phi}\lambda_2)=\cos(2h)$. If neither endpoint of the side is $1$, both cosines in the weighted mean are at most $\cos(2h)$. At least one is strictly smaller: the two nearest nontrivial roots to $1$ are nonadjacent for $m\ge4$. Hence (2) is strictly positive on every such open side.

The angular derivative in the $t$ direction is nonzero because $\Im(\bar\lambda b_1)=2\cos h\sin h$. The real implicit function theorem lets us vary $t=t_0+O(\varepsilon^2)$ to stay on the original ray. This change has zero outward projection to second order, since the unperturbed $t$ derivative is tangent to the side. The ray crosses the supporting line transversely at positive support $\cos h$, so its stochastic radius strictly increases. The column-sum defect in this construction is the cyclic difference of the modulated row parameters. If column sums were fixed, all those parameters would have to be equal.

## 2. A spare state allows a first-order increase on every side

Suppose $3\le m<n$ and $\lambda$ is a nonreal point of an open side of $\Pi_m$, including either side issuing from $1$. Use $C,x_1,\phi$ as above. Add one state whose only outgoing step is to label $a$ and whose incoming column initially vanishes. The simple eigenvalue $\lambda\ne0$ has right vector $(x_1,\omega^a/\lambda)$ and normalized left functional $(x_1^*/m,0)$. Redirect a small amount of the positive probability from row zero, destination $j$, into the new column. Projection of its eigenvalue derivative onto the outward normal is
$$
 \frac1m\left[\Re(e^{-i\phi}\omega^a/\lambda)-\cos h\right].
$$
Choose $a$ closest in direction to $e^{i\phi}\lambda$. The bracket is at least $\cos h(1/|\lambda|-1)>0$. As in §1, a small simultaneous change in $t$ restores the original angle while retaining the strictly positive normal derivative. The new state is part of an ordinary stochastic matrix of order $m+1$; pad further if needed. This deals also with the vertical side of $\Pi_3$, where the same-order coefficient (2) degenerates.

## 3. The two sides that remain, and their equality case

Every stochastic eigenvalue of order $n$ belongs to the convex hull of all roots of unity of order at most $n$. For an irreducible matrix with stationary mass $\pi$, decompose the nonnegative circulation $\pi_i A_{ij}$ into weighted directed simple cycles, loops allowed. The stationary Rayleigh quotient of the eigenvector is a convex combination of the individual cyclic-shift Rayleigh quotients on the restricted marks. Each lies in $\Pi_k$ for its cycle length $k$, by diagonalizing the shift. Terms with zero restricted norm have zero weight. For a reducible matrix, a nonzero eigenvalue belongs to an irreducible diagonal block. Rescale that block by its Perron vector and divide by its Perron root $\rho\le1$ to make it stochastic. Multiplying back by $\rho$ stays in the global convex hull which contains zero for $n\ge2$.

The line through $1$ and $\omega_n$ therefore supports $\Theta_n$, and the lazy shift realizes the entire segment doubly stochastically. Conjugation gives the other segment. Roots are attained by permutation matrices and have maximal modulus one. Every other nonreal candidate in $P_n$ either lies inside one of its polygons, where a radial increase is immediate, or is covered by §1 or §2. The real radial endpoints are $1,-1$. This proves the claimed set. If the word boundary is interpreted topologically, the same statement holds: mixing a nonreal stochastic realizer separately with the identity and the rank-one stationary projection (use any stationary probability) fills the triangle $\operatorname{conv}(0,1,\lambda)$; using instead a small negative real center from the positive stochastic matrix $(1+c)J-cI$ on the non-Perron quotient gives interior at every strict radial contraction. Equivalently, on the quotient by constants, combinations with $J$, $I$ and $(1+c)J-cI$ fill $\operatorname{conv}(-c,1,\lambda)$ for $0<c\le1/(n-1)$. For $n\ge4$ the real interior points of the diameter lie in the interior of $\Pi_4$ except its endpoints.

For the equality statement, an open point of the upper segment forces an irreducible block of size $n$: the support line meets the convex hull for all smaller orders only at $1$, and any strict Perron contraction misses it. In the circulation decomposition every nonzero cycle contribution must lie on that supporting line. A short cycle can contribute only $1$, so its marks are constant (also true for zero-norm cycles). At least one $n$-cycle is present. In its cyclic order a supporting Rayleigh vector lies in the span of the modes $1,\omega_n$: all other eigenvalues have strictly smaller normal projection. Thus its marks are $a+b\omega_n^i$ with $b\ne0$ and all distinct. Short cycles must consequently be loops. Every other $n$-cycle, by the same argument, advances around these same points by the same rotation about their mean $a$. Hence every edge of $A$ is either a loop or that directed successor. If $t_i$ is its successor probability and $\lambda=1-t+t\omega_n$, the row equation gives
$$
    t_i=t\left(1+\frac{a}{b\omega_n^i}\right).
$$
All $t_i$ are real, which forces $a=0$ since $n\ge3$. Thus $t_i=t$ throughout, giving precisely the claimed matrix.

**Scope and sources.** The Type 0 segments and the rigidity of extremal stochastic matrices have classical antecedents. Kirkland and Šmigoc classify realizers with given reduced Ito characteristic polynomials; Verbeken and Ginis report further single-eigenvalue rigidity at minimal order. Here the arguments start with one eigenvalue; neither classification is used as an input. No priority claim is made. The feature specific to the PM project is combining ordered doubly stochastic contact with the two explicit stochastic perturbations, uniformly over orders and all polygon sides. [Kirkland and Šmigoc](https://www.sciencedirect.com/science/article/pii/S0024379521004225) · [Verbeken and Ginis, preprint v2](https://arxiv.org/abs/2610.42072v2).

Strict separation from the stochastic boundary on the intervening arcs leaves open the size of the strip down to the PM radius. A quantitative fixed-ray result is in [the near-contact note](FROM-NEAR-CONTACT-TO-A-POLYGON.md).
