# Why the polygon bound can hold for mixtures of different permutations

**Working proof guide, 14 December 2026.** The [composition](https://github.com/amkokot/perfect-mirsky-hjl/blob/cdae740070f426c0f327ec5393c684365fa60085/notes/winner-prices/COMPOSITION.txt) assigns all orders. The claim under review is $D_n=\bigcup_{k\le n}\Pi_k$ except at five, where the inclusion is strict. Here $D_n$ denotes individual eigenvalues of real doubly stochastic matrices, and $\Pi_k$ is the filled convex hull of the $k$th roots of unity. This guide separates a short mathematical argument, the remaining quantitative inputs, and a possible simplification of the small-order work.

## 1. Begin with a proof one can do on a blackboard

A convex mixture of powers of a cycle acts on its first Fourier mode by the same mixture of roots. Adjoin fixed states to get the easy inclusion.

In the opposite direction let $Ax=\lambda x$. Write $A$ as the expectation of a random permutation $P$, using the convention $(Px)_i=x_{P(i)}$. A Rayleigh quotient gives an average over all the roots. That only puts $\lambda$ in their convex hull. Why should it belong to one polygon?

**Flat prefix lemma.** Suppose $h\ge3$ entries of $x$ have modulus one and the others have modulus at most $1-h(1-\cos(\pi/h))$. With no others the second condition is vacuous. Then $\lambda\in\Pi_h$.

Take any side normal $\psi=(2k+1)\pi/h$. Write the first $h$ entries as $e^{i\phi_j}$. Score a draw by

$$
\sum_{j=1}^h \Re(e^{-i(\phi_j+\psi)}x_{P(j)}).
$$

Its expectation is $h\Re(e^{-i\psi}\lambda)$. If a label leaves the prefix the score is at most $h\cos(\pi/h)$ by the size of the drop. Otherwise the angular errors sum to an odd multiple of $\pi$. Their absolute principal values sum to at least $\pi$. Reduce them to nonnegative numbers of sum $\pi$, which can only raise the score. Replacing two by their mean cannot lower their cosine sum, since their sum is at most $\pi$. Repeatedly average the largest and smallest, or choose the maximizer of least variance. The maximum is $h\cos(\pi/h)$. This proves every side.

The key is the **same list of marks on departure and arrival**. Each permutation can change every entry. Its total angle on a preserved set is still quantized. The two real costs in this proof are angular mismatch on the set and loss of radius across its boundary.

## 2. What survives when the radii vary

Sort the moduli $1=a_1\ge\cdots\ge a_n$. Let $r=|\lambda|$ and $\theta=\arg\lambda$. At each cut $h$ there is an exact identity

$$
(1-r)\sum_{i\le h}a_i
=\underbrace{\sum_{i\le h}(a_i-(Aa)_i)}_{\text{radial loss}}
+\underbrace{\sum_{i\le h}\sum_j A_{ij} a_j(1-\cos(\phi_j-\phi_i-\theta))}_{\text{angular loss}}.
$$

Zero marks may be assigned arbitrary phases. The first term is at least the expected number of exits times $a_h-a_{h+1}$ at a proper cut. The second is increasing in $h$. Both costs are measured on one eigenvector. The expectation here uses the row equations individually, while the exit count uses column balance.

There is also a free choice of angular test. On a positive prefix choose row tilts $t_i$ of total $t$. The expected change in the second cost is exactly $r\sum a_i(1-\cos t_i)$. Its quadratic bound is minimized by taking $t_i=t/(a_i\sum 1/a_j)$. This puts the same reciprocal sum in the cost of tilting and in the weighted Cauchy bound for the compulsory turn. Tilting by a common angle would lose that cancellation.

Here is the quantitative proof structure. Only the arrows through the middle box require separate estimates.

    Exterior point in a Farey sector
            |
            v
    Two available polygon sides bound 1-r
            |
            v
    +----------------------------------------------------------+
    | Two ways to constrain a single vector                    |
    |   A. Start at the vertices of the invariant hull.         |
    |      Charge exits and compulsory turns at successive cuts.|
    |      Exclude the last cut by a quantitative flat test.    |
    |                                                          |
    |   B. Alternatively take one permutation beating a side    |
    |      score. Diagonalize its cycles to localize the marks. |
    |      Price all arrivals on that same restricted vector.   |
    +----------------------------------------------------------+
            |
            v
    No eigenvector can meet the exterior inequalities

In A the invariant hull comes from $\lambda\operatorname{conv}(x)\subseteq\operatorname{conv}(x)$. The quantitative flat test is the difficult part even when no label leaves. The unweighted argument loses sharpness close to polygon edges. The proof uses two draws to measure the energy beyond an integer turn. In B a winning draw is used only to describe the vector. All other tests still see the original matrix.

## 3. One language for the small-order certificates

For complex row tests $u_i$ and real prices $p_i,q_j$, suppose

$$
\Re(\overline{u_i}x_j)\le p_i+q_j,\qquad
\sum_i(p_i+q_i)<\Re(u^*\lambda x).
$$

Multiplying by $A_{ij}$ and summing is a contradiction. Conversely for fixed marks and target these tests are complete by separation of the convex hull of the vectors $Px$ and the assignment duality theorem. Thus the real problem is to choose tests on whole sets of possible marks.

Here is a common formulation and a quantitative converse. It explains the Hermitian comparisons in [the final pentagon proof](https://github.com/amkokot/perfect-mirsky-hjl/blob/1de1fb9c7e4b0c47f555ffccf22da358e6acc80d/notes/winner-prices/PENTAGONS-13.txt). The converse below is an independent deduction. It is optional for the present proof.

Let $X$ have orthonormal columns spanning the centered subspace and write $x=Xy$, $\|y\|=1$. A nontrivial eigenvalue forces centering. Use any closed cone $K$ of positive semidefinite Hermitian matrices cut out by linear inequalities and containing the allowed $yy^*$. A winning permutation gives one inequality by expanding its score in Fourier coordinates. Mode comparisons, phase disks and assignment defects give more. A projected vector may depend linearly on $y$. Its score is still quadratic. Keep $\lambda$ in the convex hull of complex numbers $z_k$.

**Common matrix constraint.** Seek blocks $Y_{ij},T_k\in K$ with

$$
\sum_j Y_{ij}=\sum_i Y_{ij}=\sum_k T_k=H,\qquad
\operatorname{tr}H=1,\qquad
\sum_{ij} e_i e_j^* X Y_{ij}=\sum_k z_k X T_k.
$$

The row and column sums here are separate identities for every row and column. Every witness gives these blocks by multiplying $yy^*$ by the entries of $A$ and by the barycentric weights of $\lambda$. Conversely rank one of $H$ forces all blocks to be multiples of the same projector, recovering the exact eigenpair subject to the encoded cone conditions.

An infeasibility certificate consists of Hermitian prices $P_i,Q_j$ and a matrix $W$ of the size of $X$. Set $\operatorname{Her}(B)=(B+B^*)/2$. Require both

$$
P_i+Q_j-\operatorname{Her}(W^*e_i e_j^*X),\qquad
\operatorname{Her}(z_k W^* X)-\sum_i(P_i+Q_i)
$$

to pair strictly positively by trace with every nonzero member of $K$. Sum against the blocks to see the cancellation. These tests are complete for the displayed relaxation. Indeed normalize the sum of traces of **all** blocks to one instead. This is equivalent by scaling when the equalities hold. The possible residuals of the homogeneous equalities on the resulting compact convex set form a compact convex set. If it misses zero, separate strictly and test blocks one at a time. This gives exactly the two lists above. A positive definite matrix after adding nonnegative multiples of assumed nonpositive forms is a sufficient test of strict positivity.

**Why refinement works away from contact.** Suppose $z_k$ range in a bounded polygon. Let $c>0$ be the top eigenvalue of $H$, $y$ a corresponding unit eigenvector and $x=Xy$. Put $A_{ij}=y^*Y_{ij}y/c$, $b_k=y^*T_ky/c$, $\lambda=\sum b_k z_k$. Then $A$ is doubly stochastic and

$$
\|Ax-\lambda x\|_2\le
\left(1+\sqrt{\sum b_k |z_k-\lambda|^2}\right)\sqrt{(1-c)/c}.
$$

To prove this write $R=I-yy^*$. Multiply the matrix identity by $y$. Its parallel parts give $c(Ax-\lambda x)$. For the edge remainder, positive semidefinite Cauchy and the row sums give

$$
\sum_i\left|\sum_j e_j^* X R Y_{ij}y\right|^2
\le c\sum_{ij} e_j^* X R Y_{ij} R X^* e_j
=c\operatorname{tr}(RHR)=c(1-c).
$$

Here column balance removes a possible factor of the dimension. In the vertex remainder subtract $\lambda$ from $z_k$ since $RHy=0$. Apply the same Cauchy inequality in an orthonormal basis and sum to get the additional factor $\sum b_k|z_k-\lambda|^2$ in its squared bound. Divide by $c$.

In particular, on a compact polygon disjoint from $D_n$ the minimum residual over centered unit vectors, doubly stochastic matrices and points of the polygon is positive. Cover the unit sphere by finitely many caps $|v^*y|^2\ge1-\eta$. On each cap impose $v^*Hv\ge(1-\eta)\operatorname{tr}H$ by imposing that homogeneous constraint on every block. Then $c\ge1-\eta$. For sufficiently small $\eta$ the bound contradicts that minimum. Hence finite price certificates always suffice away from contact. **At a polygon edge or root the minimum can be zero.** This is exactly where the extra information about winning cycles and turns is valuable. The residual theorem supplies no uniform mesh there.

## 4. What to keep in the proof

| Orders | Input to retain | Material to leave out of the main proof |
|---|---|---|
| 1–6 | Elementary cases, cited four and six, explicit counterexample at five | A classification of the full order-five region |
| 7–8 | Separate low-order certificates and their provenance | Later searches for counterexamples |
| 9–13 | Five winner ledgers, direct angular inputs and same-vector price tests | The unfinished (5,9) profile tree at 13, superseded in full |
| 14–159 | Prefix estimates, special low-height exclusions and precise transfers from the composition | Historical order announcements and older weaker runs |
| 160–449 | [One prefix proof and three replay files](UNIFIED-160-449.md) | The transfer chain at 255–449, separate archives and cutoff splices for this block |
| 450 onward | The large-order source pinned in the composition | Any need to extend its theorem downward |

Use the [original composition](https://github.com/amkokot/perfect-mirsky-hjl/blob/cdae740070f426c0f327ec5393c684365fa60085/notes/winner-prices/COMPOSITION.txt) for exact dependency versions outside the new block. Retain the old calculation for 150–159 where the published review spans 150–254. Keep older results as provenance. The statement about the upper block concerns proving those orders. Check cross-references before retiring any files used elsewhere.

The remaining review priority is the physical estimate in PREFIX §§C–D, followed by the special transfers and the original order-eight packet archive flagged in the composition. An accounting check cannot replace those reviews. At orders where equality holds, a boundary point is on an edge of a constituent polygon and two powers of a cycle suffice there. The exceptional fifth order needs a separate argument for the unrestricted HJL question.
