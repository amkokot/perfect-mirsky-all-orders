# A nearly sharp stochastic polygon gives an approximate regular-polygon witness

Research proof for review, 15 December 2026. This is a quantitative version of the [circular contact theorem](CONTACT-ON-THE-STOCHASTIC-BOUNDARY.md). Its constants use the geometry of the selected rays. The argument works for reducible doubly stochastic matrices and repeated marks. It gives a smaller-order eigenvalue at a controlled distance; exact preservation in the open strip remains a separate problem.

Write $P_n=\bigcup_{j\le n}\Pi_j$. Let $Az=\lambda z$ for a doubly stochastic matrix of order $n$, with $\lambda=r e^{i\theta}$ nonreal. Use the convex Perron gauge $f$ on all the distinct nonzero mark rays. Its unit ball $K$ has circumradius one and contains the disk of radius $H>0$. On those rays $f(e^{i\theta}z_i)=s f(z_i)$. Put
$$
 \lambda_* = e^{i\theta}/s,\qquad \kappa=1-rs,\qquad
 h_i=f(z_i),\quad u_i=z_i/h_i,\quad v_i=\lambda_*u_i .
$$
Scale $z$ so that $\max h_i=1$. Both $u_i$ and $v_i$ are on the boundary of $K$ when $h_i>0$. Put $u_i=0$ at zero marks. At each $v_i$ choose a linear form $l_i\le f$ exposing its minimal face $F_i$. At vertices choose a normal in the interior of the normal cone so that the exposed face is the vertex itself.

## A pointwise estimate without a mixing rate

Sort $h_1\ge\cdots\ge h_n$. Write $L_j=\sum_{a\le j}h_a$ and $R_j=\sum_{a\le j}(h_a-(Ah)_a)$, with $R_0=R_n=0$. The [gauge transport identity](ONE-GAUGE-TRANSPORT-IDENTITY.md) gives $0\le R_j\le\kappa L_j$. For every row,
$$
  \sum_b A_{ib}|h_i-h_b|\le R_{i-1}+R_i\le 2\kappa L_i.                 \tag{1}
$$
In fact, for any prefix $S$ and threshold $t$ between its two boundary heights, column balance gives
$$
R_S=\sum_{a\in S,b\notin S}A_{ab}(t-h_b)+
      \sum_{a\notin S,b\in S}A_{ab}(h_b-t).
$$
Take $t=h_i$ at the cuts $i$ and $i-1$ and retain precisely the downward and upward contributions of row $i$. The end cuts contribute zero on the empty side. Ties cause no difficulty. This linear bound is stronger for the present purpose than taking a square root of the Dirichlet estimate.

## Rounding the transport on a single upper level

Choose any prefix $T$ of size $m$ with $h_m>0$ and positive gap $g=h_m-h_{m+1}$, or the full set if $h_n>0$ (put $g=+\infty$ there). Define
$$
  \delta=\min\{1-l_i(u_j): i,j\in T,\ u_j\notin F_i\},\qquad
  p_0=\frac{\kappa L_m}{\min(g,h_m\delta)} .                          \tag{2}
$$
An empty minimum is infinity. Any particular prefix of this kind has strictly positive finite face margins when present. Suppose $p_0<1$. Then there is a point $w$ in $\Pi_m$ satisfying
$$
 |\lambda_*-w|\le (2+1/|\lambda_*|)\,
 \frac{\kappa+2\kappa L_m/h_m+2p_0}{H}.                               \tag{3}
$$
For $m=1$ the same conclusion holds with $w=1$. Consequently $(1-\kappa)w$ approximates $\lambda$ with the right side multiplied by $1-\kappa$. For $m\ge2$ that scaled point belongs to $\Pi_m$ and is an actual eigenvalue of a circulant doubly stochastic matrix of order $m$. In the singleton case the scaled point belongs to $\Pi_2$.

**Proof.** Draw a permutation from any Birkhoff decomposition of $A$. The probability of breaking $T$ is at most $R_m/g$. The probability of using any inside-to-inside pair with $u_j\notin F_i$ is at most $(\kappa L_m-R_m)/(h_m\delta)$ by the nonnegative gauge costs in the same cut. Their sum is bounded by $p_0$. An event with a missing denominator in (2) is empty. Condition on avoiding both events. The conditional law restricts to a doubly stochastic matrix on $T$, and its output $y_i$ on source marks $u_i$ belongs to $F_i$. Conditioning costs at most $2p_0$ in each row since all $|u_j|\le1$. Meanwhile the eigen-equation gives
$$
 |(Au)_i-\lambda u_i|\le h_i^{-1}\sum_j A_{ij}|h_j-h_i|,\qquad
 |\lambda u_i-v_i|\le\kappa .
$$
By (1) every $y_i$ is within $b=2p_0+2\kappa L_m/h_m+\kappa$ of $v_i$.

Sort the outputs along each target face to match the ordering of the $v_i$. Sorting real positions on a line cannot increase their maximum discrepancy from another sorted list. Vertex groups are constant. The conditioned matrix with correspondingly permuted rows still has uniform column sums. Call the sorted output $y'$. The circular construction in §2 of the contact theorem applies with original sources $u_T$ and target groups determined by $v_T$. It only uses the common cyclic order, the face assignment and equal column masses. An output that lands on an endpoint may retain its assigned edge group. A subset of marks can lie in a semicircle: all orders here are read on the boundary of the original $K$ about its interior origin. We get
$$
   y'=DCu_T,\qquad C=(1-t)S^j+t S^{j+1},\quad 0\le D\le I,
   \qquad \|DCu_T-\lambda_*u_T\|_2/\|u_T\|_2\le b/H.
$$
Here $S$ is a cyclic shift on the $m$ retained labels in their circular order; $D$ is a real symmetric doubly stochastic matrix. The norm bound follows from $|u_i|\ge H$. If $m=1$ both matrices are the identity.

**An elementary residual estimate.** For any unit vector $x$, a contraction $C$ and a positive semidefinite contraction $D$, put $c=\langle x,Cx\rangle$ with the conjugate-first convention. If $\|DCx-\mu x\|\le\epsilon$ and $a=|\mu|>0$, then
$$
     \operatorname{dist}(\mu,[0,c])\le (2+1/a)\epsilon.                \tag{4}
$$
Indeed $d=\langle Cx,DCx\rangle\ge\|DCx\|^2\ge(a-\epsilon)_+^2$ is real and $|d-\bar\mu c|\le\epsilon$. For $d\ge a^2$, take $w=a^2 c/d$ so $|w-\mu|\le\epsilon/a$. Otherwise take $w=c$ and use $a^2-d\le2a\epsilon$. In our case $c$ is a convex combination of two adjacent *mark autocorrelations* $\langle x,S^jx\rangle$ and $\langle x,S^{j+1}x\rangle$. Each lies in $\Pi_m$ by diagonalizing the cyclic shift. This proves (3). At exact contact (4) gives the smaller explicit triangle with these two autocorrelations and zero as its vertices. No square-root compression or eigenvalue perturbation theorem is necessary.

## What is uniform

For fixed nonzero mark rays, their multiplicities, $n$ and $\theta$, the same $K,H,\lambda_*$ and forms can be used throughout. Let $\delta_0$ be the smallest positive off-face cost across the entire mesh, or infinity if none. There is a cut above height $1/2$ with $h_m\ge1/2$ and $g\ge1/(2n)$, allowing the full prefix: partition $[1/2,1]$ at the distinct interior heights and choose its longest empty interval. Thus $p_0\le B\kappa$ with $B=n\max(2n,2/\delta_0)$. Setting $C=(2+1/|\lambda_*|)(1+4n+2B)/H$ gives
$$
  \kappa\ge\min\{1/B,\ \operatorname{dist}(\lambda_*,P_n)/C\}.         \tag{5}
$$
In particular a mesh whose stochastic extremal eigenvalue falls beyond the polygon union has an explicit forbidden interval of radii immediately below its extremum. This estimate uses no spectral gap, curvature lower bound or lower bound on the positive entries of $A$. Flat faces and repeated marks are allowed. Its deterioration when different faces almost merge is explicit in $\delta_0$. Controlling that deterioration over changing meshes, or removing it by grouping nearly coplanar faces, would extend the argument toward the open strip. The finite order replay does not rely on (3).

## The model class has exactly the regular polygon as its spectrum union

For $m\ge2$, take all $DC$ with $D$ symmetric positive semidefinite doubly stochastic, $C=(1-t)S^j+tS^{j+1}$, $0\le t\le1$, and $j$ arbitrary. Their hull of attainable eigenvalues (the union of the spectra, with no further convexification) is precisely $\Pi_m$. Inclusion follows from the zero-residual case of (4), with zero handled separately. Conversely write any point of $\Pi_m$ as $q[(1-t)\omega^j+t\omega^{j+1}]$ with $0\le q,t\le1$ and $\omega=e^{2\pi i/m}$. Take $D=qI+(1-q)\mathbf1\mathbf1^T/m$. The first nonconstant Fourier vector gives that very point. This identifies the class produced by ordered contact, even though its individual matrices need not be normal.
