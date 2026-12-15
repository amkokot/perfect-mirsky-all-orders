# The exact price of the remaining eigenvector equations

This is a continuation of [the cyclic potential theorem](ONE-CYCLIC-POTENTIAL.md). There the head test gave an exact polygon for every permutation. Here the remaining rows of the **actual eigen-equation** can cover tails beyond that inset. The result is one convex extension test, shared by all polygon sides. The choice of the head remains a hypothesis.

Use that note's notation $x_i,C,s_j,h_j,w_i$, with only the head inequalities $s_j\cdot x_i\le h_j+w_i$ assumed. Condition (3) there is one way to guarantee them. Let $t_p$ be the remaining coordinates. They may also be extreme points of the whole hull, so the head can omit a nearly flat vertex. Put
$$
     g_0(u)=\max_j(s_j\cdot u-h_j).
$$
The head equalities give $g_0(x_i)=w_i$. Choose **one** finite convex $g$ on the plane such that $g\ge g_0$ and $g(x_i)=w_i$. If
$$
                   \sum_p g(\lambda t_p)\ge\sum_p g(t_p),             \tag{1}
$$
then $\lambda\in\Pi_m$. Polygon membership supplies a same-eigenvalue cyclic witness at order $m$ (at most three cyclic permutations by planar convexity, two on a side). When $m<n$ this gives a strictly smaller witness. No eigenvector is transferred to it.

Indeed write $\phi_k=(2k+1)\pi/m$. An exact identity for any doubly stochastic $A$ with $Az=\lambda z$ is
$$
\begin{split}
 |C|\,[\cos(\pi/m)-\Re(e^{-i\phi_k}\lambda)]={}&
 \sum_{i<m,l} A_{il}\big[h_{i+k}+g(z_l)-s_{i+k}\cdot z_l\big]\\
 &+ \sum_p\big[(Ag(z))_p-g(t_p)\big].
\end{split}                                                         \tag{2}
$$
In the last sum $p$ indexes tail rows. The first term is nonnegative. The second dominates the left minus right sides of (1) by Jensen in the tail rows. To verify the identity, the head support constants sum to $|C|\cos(\pi/m)-\sum_iw_i$ by equality on a cyclic shift. The columns sum to one, and the head row costs sum to $|C|\Re(e^{-i\phi_k}\lambda)$. This proves all sides with the same $g$. An inexpensive sufficient condition is an affine function $a$ below the head prices and above $g_0$ on the tails, with $\sum_p[a(\lambda t_p)-a(t_p)]\ge0$. Use $g=\max(g_0,a)$. Centered tails make the last difference zero. For tails all at the origin the choice $g=g_0$ works immediately, regardless of the location of the origin relative to the old inset.

## Exact finite optimization and its obstruction

For each tail choose an affine function $a_p$, and introduce one real number $v_q$ per tail. Maximize
$$
           \sum_p a_p(\lambda t_p)-\sum_q v_q
$$
subject to
$$
 a_p(x_i)\le w_i,\qquad
 v_q\ge g_0(t_q),\qquad
 a_p(t_q)\le v_q \quad (\text{all eligible indices}).               \tag{3}
$$
This is the exact best margin in (1). From feasible variables use $g=\max(g_0,a_1,\ldots,a_{|T|})$, so the achieved convex margin is at least the objective. Conversely take a supporting affine function to a candidate $g$ at each $\lambda t_p$, and put $v_q=g(t_q)$. In an actual eigenproblem the dual below is feasible using the tail rows of $A$ itself, even if a tail is outside the head hull. Thus the primal is bounded and attains its maximum. The proof makes no assumption that the omitted coordinates are inside the head. It uses $4|T|$ real scalar variables, regardless of head size. All sides have already been incorporated in $g_0$. With one tail this uses a single plane and one scalar.

The dual makes a failure informative. Each tail image must be written
$$
 \lambda t_p=\sum_i A'_{pi}x_i+\sum_q B_{pq}t_q,\qquad
 \sum_i A'_{pi}+\sum_q B_{pq}=1,\qquad
 \sum_p B_{pq}\le1,
$$
with nonnegative coefficients. Minimize
$$
       \sum_{p,i} A'_{pi}w_i-\sum_q(1-\sum_p B_{pq})g_0(t_q).         \tag{4}
$$
The constraints are the constant and linear coefficients of the free affine planes in (3); the column deficits are the multipliers of the lower bounds on $v_q$. Finite linear programming duality equates (3) and (4). A negative value requires positive transport from the head and strictly more lost tail price than incoming head price. If a separate feasible choice has $A'=0$, then $B$ is already doubly stochastic on the tails and realizes the same eigenvalue there whenever their mark vector is nonzero. The two tests can be tried independently.

The remaining selection problem can thus be stated quite concretely. Find a cyclic head with nonnegative margin (3), a self-contained nonzero tail, or use the strict price imbalance (4) in the radial budget. An arbitrary convex separator for the tails has to respect the specified values on the head and the head supporting planes. The formula leaves this compatibility visible. Neither the finite program for a *given* witness nor the price identity proves that every witness admits such a head.


## One exceptional value, of any multiplicity

When every omitted coordinate equals $t\ne0$ there is no need to solve (3). For $c=g_0(t)$ define the convex set
$$
 L_c=\left\{\sum_i p_ix_i:\ p_i\ge0,\ \sum_i p_i=1,\ \sum_i p_iw_i<c\right\}.
$$
For $\lambda\ne1$, the optimal margin is negative **if and only if** the ray
$$
        t+s(\lambda-1)t,\qquad s\ge1,                                \tag{5}
$$
meets $L_c$. In particular every actual eigenvalue outside $\Pi_m$ must have $\lambda t=(1-b)u+bt$ for some $u\in L_c$, $0\le b<1$. If $t=0$ the Jensen margin is zero. This applies when the deleted mark is exterior to the chosen head, and allows any number of its copies.

To see the equivalence, average the dual rows over all copies of the exceptional value. If $b$ is the fraction received from tail columns, then
$$
   \lambda t=bt+(1-b)u,\qquad u=\sum p_ix_i .
$$
At $\lambda\ne1$ one has $b<1$. The objective per copy is $(1-b)(\sum p_iw_i-c)$, which is negative precisely under (5). Conversely any such barycentric combination gives a feasible dual with that cost by distributing the fraction $b$ uniformly over all copies of $t$. The column caps on the omitted labels hold. There is intentionally no head-column cap in this dual, since their prices were fixed in the primal.

For a fixed configuration this gives an explicit second polygon in the eigenvalue plane: take the closed simplex section $\sum p_iw_i\le c$, project it by $p\mapsto\sum p_ix_i$, add the point $t$, take the convex hull and divide by $t$. If the section is empty, the head alone certifies $\Pi_m$. Otherwise the actual eigenvalues lie in the union of $\Pi_m$ and that second polygon. Its candidate vertices are the low-price head marks, the intersections of the price level with segments joining a high- and low-price head mark, and $t$, followed by the division. This follows because every vertex of a simplex cut by one halfspace is an original vertex or is on an original edge. Several choices of omitted coordinate give simultaneous outer bounds. Thus one may delete a low-turn vertex, apply the half-mean turning test on the retained head, and examine the residual polygon. This is a geometric selection test for whole families specified by inequalities on their marks; universal coverage by such deletions is open.


### A five-mark family where deletion really adds information

Take the centered ordered marks
$$
   x=(-8-8i,\ 12-8i,\ 12-3i,\ -38+22i),\qquad t=22-3i .
$$
For **every** doubly stochastic matrix having these marks as an eigenvector, the eigenvalue lies in the square $\Pi_4$ and has a four-state cyclic realization. The same holds in a relatively open neighborhood in the space of centered five-mark vectors. The old all-assignment inset rejects this example. Order five is a dimension in which the unrestricted ordinary PM assertion fails.

Here $C=-50-55i$. To do the arithmetic in integers, multiply the four unit normals and all prices by the same positive factor $\sqrt2|C|$. The resulting normals are $5-105i,105+5i,-5+105i,-105-5i$, and (1) of the cyclic potential note gives $w=(0,100,125,3000)$, $h=(800,1120,-500,880)$. The head slacks in row order are
$$
 \begin{pmatrix}0&0&550&6300\\2000&0&0&8000\\300&500&0&0\\0&2200&2250&0\end{pmatrix}.
$$
The exceptional price is $c=g_0(t)=1175>0$, so $t$ is strictly outside the inset. Three head vertices have price below $c$ and the fourth has price above it. The closed projected simplex section therefore has six candidate vertices: those three low vertices and their three interpolations with the fourth at price 1175. After division by $t$, their square norms $|\Re z|+|\Im z|$ are, respectively,
$$
 352/493,\quad 428/493,\quad 303/493,\qquad
 469/493,\quad 5863/14297,\quad 6261/11339 .
$$
All are strictly below one, whereas the omitted high-price head vertex itself gives $1272/493>1$ after division by $t$. Adding the point $t/t=1$ leaves the full residual polygon in the square. All unused head inequalities and all six section-vertex tests are strict, the tight adjacent equalities persist by construction, and the ordering of the price level relative to the four prices is strict. These facts give the stated open family by continuity.

Nonreal examples in this family are nonvacuous. For any one of these centered vectors let $U$ have columns $\Re z,\Im z$, and let $J=\left(\begin{smallmatrix}0&1\\-1&0\end{smallmatrix}\right)$. Then $\mathbf1\mathbf1^T/5+\epsilon UJ(U^TU)^{-1}U^T$ has unit row and column sums and is positive for sufficiently small positive $\epsilon$. It sends $z$ to $i\epsilon z$. This supplies existence; the square bound above holds for *all* realizing matrices, including ones unrelated to this construction.
