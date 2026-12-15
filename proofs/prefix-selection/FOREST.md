# Sorting with prescribed arrivals

Research lemma for review. This strengthens the [last-destination argument](LAST-DESTINATION.md) and gives an exact way to retain several exceptional rows. It also explains why two-arm cycles occur. The underlying operation is merging cycles along the edges of a forest.

## Statement

Take one consecutive indecomposable block of (1) in [JOINT-GRID](JOINT-GRID.md). Keep the directions $\psi_i$ fixed. The score for a permutation $P$ of the block is
$$
\max_{\phi}\sum_i b_i a_{P(i)}
\cos(\phi_{P(i)}-\phi_i-\psi_i).
$$
All $a_i,b_i$ are nonnegative. Partition the rows into classes and prescribe the **set** of destinations of each class, with compatible sizes and all destinations used once. Any number of individual rows can be fixed as singleton classes. The classes are internal to this block.

In each class order the rows by decreasing $b_i$, and assign its destinations by decreasing $a_j$. Break ties in any fixed way. Call the resulting permutation $S$. Draw a vertex for each cycle of $S$. For every adjacent pair of rows in each class order, put an edge between the cycles containing these two rows. Keep parallel edges distinct and discard loops.

**Forest lemma.** For every compatible indecomposable $P$ there is a compatible indecomposable $Q$ with score at least as large, obtained from $S$ by swapping the arrivals on a forest of these edges, in some order, once per edge. Each cycle of $Q$ is a union of cycles of $P$. If $P$ is required to be a single cycle, it suffices to take spanning trees. Without this requirement the forest need not span each connected component of the available graph.

Consequently, one can take the maximum over such forests and orders, retaining indecomposable outputs. Charges depending on the prescribed sets, the radii and the indecomposable intervals stay unchanged. One can optimize separately over each output cycle, with its own turn. When the radii are variables in sorted order, tie breaking by index permits the same forest list throughout the radius polytope. The usual radius-vertex argument applies for linear charges.

## Proof

Build $P$ from $S$ by adjacent swaps within classes, each increasing the inversion count in that class. Such a word exists by reversing a sort. On the cycles of $S$ consider only edges used in the word. Take any spanning forest of **this used graph**, retaining one occurrence of each chosen edge in word order. Denote the result of the shorter word by $Q$.

Swapping two arrivals amounts to right multiplication by a transposition of rows. If the rows are on different cycles this merges the two cycles. Each retained edge connects two different components of the forest constructed so far. Induction therefore gives exactly one cycle of $Q$ per component of the used graph. All swaps of the full word stayed inside these components. Thus each is $P$-invariant. In particular any preserved prefix of $Q$ would also be preserved by $P$, proving indecomposability. Applying the construction separately inside each original block keeps all the original cuts as well.

Fix a component. In each of its classes read only the rows of this component in their original class order. The initial arrivals are sorted, every swap of the full word that touches this list is internal and adjacent, and the shorter word is a subword. For every threshold in the initial arrival order, count arrivals beyond the threshold among the first $k$ rows. A full increasing swap at $k$ sets that count to
$$
\min(N_{k-1}+1,N_{k+1}).
$$
All other counts are unchanged. This expression is nondecreasing in both arguments and is an upper bound even if the shorter word skips that swap. The shorter counts are therefore no larger at every prefix. The positive-part argument of JOINT-GRID shows that the log products for $Q$ majorize those for $P$ on this class in this component. Summing the positive-part inequalities over the classes gives the same majorization **within this component**.

The principal phase errors of $P$ there have absolute sum at least the distance of $\sum_i\psi_i$ to $2\pi\mathbb Z$ on that component. Shrink the absolute errors to that total and maximize over all allocations. The resulting score increases under the log majorization just proved, by the two-coordinate calculation in JOINT-GRID. The new allocation is attainable since $Q$ has a single cycle there. Give the errors the same appropriate sign and propagate phases once around that cycle. Apply this independently in all components. Zeros follow by continuity, approximating tied weights in the chosen orders. This proves the lemma.

## Consequences

* With a single class and both lists in rank order, $S$ is the identity and the graph is a path. Indecomposability requires all the edges. This recovers the two-arm reduction.
* Fix just $P(i)=j$ with the other factors in rank order. If $i\ne j$, $S$ has one cycle on the interval between $i$ and $j$, inclusive, and fixes the other labels. The sorted free list shifts by one inside that interval. Every cut strictly before the interval or at or beyond its upper endpoint needs a swap across that cut, since the prescribed edge stays on one side. The corresponding adjacent free-row edges join all the outside labels to the interval in two paths. Hence one cycle still suffices, even if $b_i$ has no order relation to the other factors. If $i=j$, the pinned loop is isolated. The remaining rows form one cycle by the same cut argument after deletion of the loop. At a block endpoint such a pin is impossible on a nonsingleton indecomposable block.
* A pin inside the block can require a cycle outside the usual two-arm list. For instance $P=(1\,4\,5\,2\,3)$, in cycle notation, has $P(2)=3$. It is obtained from the sorted completion $(2\,3)$ by swapping arrivals successively on row pairs $(3,4),(1,3),(4,5)$ in free order $1,3,4,5$. The cycle has an ascent after descending from its maximum when read from its minimum. The forest test keeps it. For the last row the two-arm list already suffices and the joint grid carries the needed destination.
* For many pins with the rest in one class, let $f$ be the number of free rows. There are at most $3^{f-1}$ products when $f\ge1$. With $k$ selected adjacent pairs, only the relative order of selected neighbors matters, since disjoint swaps commute. This gives at most $2^k$ products per subset, before the forest test. The forest lemma preserves exactness for several pins even when simply dropping all optional swaps would leave incompatible turns on different cycles.

This optimizes a necessary inequality for PM. The freedom to choose phases anew for every permutation is essential in the proof. It makes no claim that an actual eigenvector or eigenvalue is preserved under these swaps.

## The comparison also pays an explicit inversion loss

There is slack in the sorting step whenever a component has turn $T<\pi$. Let $H(x,T)$ be the optimized angular sum in JOINT-GRID with log coefficients $x$. Then
$$
H(x,T)-\cos(T/2)\sum_i e^{x_i}
$$
still increases under majorization. To see it, start a two-coordinate spread $x_i\ge x_j$ at an optimal allocation with $u_i\le u_j$. Since $u_i+u_j\le T$, $\cos u_i\ge\cos(T/2)$. Keep that allocation during the spread. The derivative of the adjusted score is
$$
(e^{x_i+t}-e^{x_j-t})(\cos u_i-\cos(T/2))
+e^{x_j-t}(\cos u_i-\cos u_j)\ge0.
$$
Reoptimizing can only help.

Thus on each forest component $C$ the increase in phase score is at least
$$
\cos(T_C/2)\sum_{i\in C} b_i(a_{Q(i)}-a_{P(i)}),\qquad
T_C=\operatorname{dist}\left(\sum_{i\in C}\psi_i,2\pi\mathbb Z\right).
$$
The sum is nonnegative by the prefix comparison. This allows additional assignment prices. For example take a common $\gamma\le\min_C\cos(T_C/2)$ and add $\sum_i D_{i,P(i)}$ to the score. It suffices that $B_{ij}=D_{ij}+\gamma b_i a_j$ satisfy
$$
B_{ij}+B_{kl}\ge B_{il}+B_{kj}
$$
whenever rows $i,k$ and columns $j,l$ are in the indicated orders within a class. Summation by parts against the same prefix counts shows that the $B$ sum increases. Taking $\gamma=0$ always allows the usual assignment inequality. If one cycle is required, the turn of the entire block is known and one may use $\gamma=\cos(T/2)$. Radius-vertex reduction in this extension requires the resulting fixed-permutation objective to be linear or convex in the radii, as it is for linear prices.

## A freely placed single pin still costs polynomial time

For one fixed arrow with the other factors in rank order, one can retain the radius optimization of JOINT-GRID without listing forests. Delete row $i$ and column $j$, preserving order on both sides. Let $r_s,c_s$ be the original labels of the remaining rows and columns. For $i\ne j$ put $u=\min(i,j),v=\max(i,j)$. Exactly the boundaries
$$
1,\ldots,u-1\quad\text{and}\quad v-1,\ldots,m-2
$$
in the free list must occur for indecomposability, where $m$ is the block size. They are forced by the outside cuts. All other adjacent free pairs are internal to the nontrivial initial cycle, so they are loops in the graph and can be dropped. When $v=u+1$ the two ranges form one run. For $i=j$ all free boundaries are required, since deleting a loop in a decomposable free permutation cannot repair a preserved cut. Handle $m=1$ separately.

On each run the compressed permutation is an ordinary two-arm cycle on its incident positions. Isolated positions are identities. Conversely these products break every required cut, and the prescribed arrow takes care of cuts between $i$ and $j$ when they differ. Price the edge $s\to t$ in free coordinates using $b_{r_s}a_{c_t}$. In the nonloop case use **one** total integer angle budget across the runs, isolated positions and prescribed edge. The lifted permutation is a single cycle even when the compressed permutation has more than one. In the loop case price the pinned angle separately with direction $\psi_i$ and give the remaining cycle its own total.

For clarity, fix the endpoint levels of the block and the radii of $i,j$ from the common finite level list. Sweep the free positions from left to right. At position $s$ introduce $a_{c_s}$, checking ordering and bounds in original column order and inserting the missing fixed column when crossed. Charge the linear target by column once. The two-arm recurrence keeps its unfinished endpoints and the needed column value, plus the total angle used. A closed run passes its best value at each last level and angle total to the next run. Terms on the fixed edge and any linear charge involving $a_i,a_j$ are already determined once its angle is chosen. The number of endpoint indices, radius levels and angle counters stored at any step is bounded by an absolute constant. Trying each $j$ and joining the blocks as in JOINT-GRID is therefore polynomial in $n$ and the resolution $K$. With an unordered exceptional factor one may bound the rounding allowance by $\pi^2\max b_i\sum U_i/(8K^2)$ using the common rounding proof. Exact unrounded comparisons precede the grid approximation.

As a combinatorial check, [forestcheck.py](forestcheck.py) runs through every indecomposable permutation of size at most six, every subset of pinned rows and both orders of the free row list. It tests preservation of the pins, indecomposability, cycle containment and the per-component prefix comparisons in 64,028 trials. The check is illustrative and does not enter the proof.
