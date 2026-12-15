# Selecting a prefix by the cost of a return

Private ordinary Perfect–Mirsky research, 15 December 2026. For independent review.

**Result.** The same angular cut proof now covers every ordinary PM order from **26**. The previous threshold was [29](ONE-CHORD-TEST-FROM-TWENTY-NINE.md). In the 7–39 census this replaces 217 more order–sector incidences of the longer proof. It does not settle any new order of PM or establish HJL.

| Original order | 23 | 24 | 25 | 26 | 27 | 28 |
|---|---:|---:|---:|---:|---:|---:|
| Covered by the common method | 69/85 | 84/89 | 97/99 | 105/105 | 114/114 | 120/120 |

## Which marks should we use?

Take the largest moduli first. At any proper cut either the next mark is still as large as the smallest possible hull vertex, or **the same prefix both samples every hull direction needed in the proof and controls the flux into the omitted rows**. A long jump down the list makes this second estimate stronger. This is the finite use of the [spiral argument](SPLITTING-A-CONVEX-POLYGON.md). We use its quantitative angular inequality directly. Its limiting split theorem would require a neighborhood size we do not know, and no clustering or regularity assumption on an eigenvector is made here.

We give the changes to [A1–A6](PM-FROM-40.md) and [the common finite proof](THROUGH-TWENTY-NINE.md). Let $Az=\lambda z$ with $A$ doubly stochastic, $r=|\lambda|\ge1-E>0$, $a_i=|z_i|$ in decreasing order, $a_1=1$. At cut $h$ put $g=a_h-a_{h+1}$, $\mu=h^{-1}\sum_{i\le h}a_i$, $C=\sum_{i\le h<j} A_{ij}$ and
$$
 U=\sum_{i\le h}((Aa)_i-ra_i),\qquad
 R=(1-r)h\mu-U,\qquad D=Eh\mu-U.
$$
Thus $0\le gC\le R\le D$ by the column sums. Let $H$ be a lower bound for all vertex radii of the marked hull, with no restriction on the other radii.

## 1. One inequality for the next radius and the entire tail

Assume $a_{h+1}<H$. Write $\lambda^d=r^d e^{i\delta}$, $0<\delta<\pi$, reflecting if necessary. Let $b_i$ be the half-gap to the next ray in the prefix in this orientation, including zero gaps at ties. For any $0<s<\pi/2$ put $c_i=\min(b_i,s)$ and $A_s=\sec s-1$. Then
$$
 U+A_s a_{h+1} C\ \ge\ \mu B_s,\quad
 B_s=\frac{r^d}{1+r+\cdots+r^{d-1}}
 \left[\sin\delta\,\frac{\sum_{i\le h}a_i\tan c_i}{\mu}-h(1-\cos\delta)\right]_+.       \tag{1}
$$
In (1) any lower bound for $B_s$ works.

Indeed run the chain from each initial prefix row until the first exit or time $d$. At time $j$ the complex martingale is $\lambda^{d-j}z_{X_j}$. The modulus has conditional drift $r^{d-1-j}((Aa)_{X_j}-ra_{X_j})$. The surviving mass on each label is at most one by the column sums. In the initial row's frame score the stopped mark by $\Re+\tan(c_i)\Im$. A survivor scores at most its modulus, since it avoids the open arc $(0,2c_i)$. A first exit at step $j+1$ scores at most its modulus plus $A_s r^{d-1-j}a_{h+1}$. The total probability of those first exits across initial rows is at most $C$. Hence the same geometric sum multiplies the drift and the extra exit charge. Subtract the initial moduli and use nonnegativity to obtain (1).

Two consequences do different jobs.

* In an angular bin $w_0\le U/(E\mu)\le w_1$, write $L=E(h-w_0)$. If $B_s>Ew_1$, put $q=A_s L/(B_s-Ew_1+A_s L)$, otherwise put $q=1$. Then
$$
          a_{h+1}\ge\min\{H,(1-q)a_h\}.                           \tag{2}
$$
Indeed $(B_s-Ew_1)g\le A_s L a_{h+1}$ in the second alternative. This remains valid at $g=0$. Thus an incoming bound $x$ on $(H-a_h)_+$ propagates to $x+q(H-x)$ for $0\le x\le H$. The old additive cap $g\le q$ remains available on any window without a restart.
* Under a trial $g>l>1-H$, the selected prefix contains all vertices automatically. Write $t=A_s(1-l)/l$. When $t<1$,
$$
             R\le D\le \mu\,\frac{Eh-B_s}{1-t}.                       \tag{3}
$$
Indeed $A_s a_{h+1} C\le tD$. The checker uses $\mu\le1$ and skips negative numerators. This bounds the single debit used by **every** subsequent band test. In particular with $j=n-h$, $S=\sum_{i>h}a_i^2$, and a supporting direction of the convex hull of roots through order $j$ with support $1-c$ and projection of $\lambda$ at least $1-o$, section 2 of the common finite proof requires
$$
             [c(1-R/l)-o]S\le a_{h+1}R .
$$
A long radial gap forces cheap transport out of the selected prefix just where the omitted labels can require expensive transport back into it.

To evaluate (1), the spiral bound $\sum b_i^2\le\pi\eta$ on the vertices survives arbitrary subdivision by interior rays. Here $\eta$ is the upper return angle in §4 of [the finite estimates](SMALL-ORDERS.md), possibly from the reverse return. The sum of squares is orientation independent. Use the existing A5 lower bound $W\ge0$ for $\sum a_i c_i/\mu$, with zero if inconclusive. Jensen with weights $a_i/(h\mu)$ gives $\sum a_i\tan c_i/\mu\ge W+W^3/(3h^2)$. The geometric prefactor increases with $r$ by division through by $r^d$. At $1-E$, Taylor's theorem bounds its numerator below by $1-dE+\binom d2 E^2(1-(d-2)E)$ and its denominator above by $d[1-(d-1)E/2+(d-1)(d-2)E^2/6]$. We use $dE<1$, the old bound as a fallback, and the cosine polynomial through degree six as a lower bound at $s$ and at $\delta_{\max}<1$. Restrict trials to $s<1.4$.

## 2. A terminal cut can afford less earlier leakage

At terminal rank $m$ use a trial gap $G\le1$ as in A4, with $G=1$ at full rank. Price the first $h<m$ rows at $b>1$ and the rest through $m$ at one. With $b_i$ these prices, write $v_i=b_i a_i$, $L_b=\sum v_i$, $Q=\sum 1/v_i$, $J=\sum 1/v_i^3$, all through $m$. Let $\nu$ lower-bound the distance of $m\arg\lambda/(2\pi)$ to an integer. Assume $GQ\ge\pi^2/2$ and $\pi/(Q a_m)\le\beta\le.70$. Then
$$
 \begin{split}
 \epsilon&=\frac{\pi^2 J}{12Q^3(1-\beta^2)},\\
 (b-1)D_h &\le E L_b-\frac{2\pi^2}{Q}
 \left[\frac{1-\epsilon}{4}-(1-E)(1/2-\nu)^2\right]_+.              \tag{4}
 \end{split}
$$

To see this, tilt to the nearest half-turn using reciprocal weights as in A3. Preservation costs at least $\pi^2(1-\epsilon)/(2Q)$. In detail the common tangent slope is $k=\pi/Q$. The subtracted intercept for weight $v$ is $v F(k/v)$ where $F(u)=u\arcsin u-1+\sqrt{1-u^2}$. The A3 rearrangement bounds the sum of those intercepts on any preserving permutation by the original pairing. Since $F''(u)=(1-u^2)^{-1/2}$, all coefficients after the constant in its series are at most $1/2$. Integrating twice gives $F(u)\le u^2/2+u^4/[24(1-\beta^2)]$ for $0\le u\le\beta$. Subtract the sum from $k\pi$. A terminal break pays at least $G$ instead. One may also take the old $\epsilon=\beta^2/[12(1-\beta^2)]$ when its rounded estimate is better.

The tilt cost is at most $T=2\pi^2(1/2-\nu)^2/Q$. Before dropping slack the expectation in (W), keeping $R_m$ and $(b-1)D_h$, is at most
$$
 E L_b+r T-[r-(1-E)]\sum_{i\le m}a_i .
$$
Here $T\le G\le1\le\sum a_i$, so $rT$ together with the subtracted term costs at most $(1-E)T$. This proves (4), using $D_h\le E\sum_{i\le h}a_i$ when the bracket is nonpositive. This step matters because the state in the finite proof controls the budget $D_h$, which can exceed the physical flow $R_h$.

Use the current floors to bound $J$ from above and $Q\ge h/b+m-h$ for $\epsilon$. With these fixed, maximize the right side by the same prefix filling rule as A4. We also try $b=1.3,1.5$. No additional search over marks or permutations is needed.

## 3. When selection identifies the vertices exactly

Suppose the hull has at least $h$ vertices and $g>1-H$ at rank $h$. Then **the selected marks are exactly the vertices, once each**. There is no need to identify the vertices by a permutation search. The same conclusion holds when $h=n$ and there are at least $h$ vertices. Two useful consequences follow.

First, if $K$ contains the centered disk of radius $H_0\ge .71$, test
$$
      4hH^2(1-2H_0\sqrt{1-H_0^2})\ge\pi^2 .                       \tag{5}
$$
Under (5), the full cut is impossible for an exterior witness and at a proper cut
$$
                   g\le\max\{1-H,\pi^2/(2hH)\}.                  \tag{6}
$$
In fact the tangent bias on the perimeter is bounded in absolute value by $\arccos H_0$. With $a=\pi/2-2\arccos H_0$, the [paired inversion inequality](PAIRED-INVERSIONS-AND-PERIMETER.md) charges a stuck matching at least $8H^2\sin^2(a/2)$ in squared distance. By (5) this covers $2(1-\cos(\pi/h))\sum_{i\le h}a_i^2\le\pi^2/h$. Thus permutations preserving this prefix satisfy the polygon side. A leaking permutation loses at least $a_hg$ in the unnormalized side score by [the arbitrary-tail calculation](ANGULAR-MATCHING-WITH-ARBITRARY-TAILS.md), also enough if the proposed cap is violated. Average using the head eigen-equations. The cruder sufficient test $h\ge14$, $H,H_0\ge.91$ follows by substitution. For a padded witness, every selected radius is positive, as required to use $\Pi_h$ at the original order.

Second, when testing a gap interval $(l,u]$ with $l>1-H$ at the initial rank, keep the short interval $[v,w]$ containing the last vertex radius. One may simultaneously

* raise the minimum vertex height to $v$ and retain the old disk bound,
* lower the ceiling on **every** omitted radius to $w-l$.

If $w\le l$ the interval is impossible. Otherwise both changes hold throughout the conditional argument, including in (3) with $t=A_s(w-l)/l$, in all estimates of band mass, and in the suffix filling rule. The checker uses this only on a fixed vertex count, covers $[H,1]$ in increments of $.01$ and requires every resulting interval to pass. The bottom bin of an unconditional gap split still includes zero. This single extra scalar avoids optimizing the mark positions. The proof for $(27,14,15)$ uses this option. It was still inconclusive near $t=7839/16384$ in the preceding run without the two refinements of this section.

## 4. Replay conventions

The [driver](select1486-replay.py) reconstructs the expanded [common chord comparison](ONE-CHORD-TEST-FROM-TWENTY-NINE.md) with the insertions above and checks both source digests for every setting. The rational tests for the generated inequalities are unchanged except that the angular balance test of §2 of [the finite estimates](SMALL-ORDERS.md) is also allowed at $h=27$. The proof there needs $1.28+\pi/h<1.5$ and $2(1.28+\pi/h)<2.8$, both true at 27. The guard checks the numerical hypotheses at the actual rank. The two-sine polygon deficit formula in §4 there is used throughout. No new absorption constant is needed.

The settings record which valid estimates were tried. Setting 1477 uses (2) with the old A5 gain, and (4). Setting 1480 adds the geometric sum, Jensen improvement, (3) and finer angular trials for $d\ge10$. Setting 1483 also uses §3 with the cruder sufficient test. Setting 1484 additionally caps the optional imaginary-part lower estimate at 1,000 to avoid overflow in a later product. Weakening this lower bound is safe. Setting 1486 uses (5) directly, including when a count interval is known. Every successful setting proves the same statement. Search paths can change when bounds change. In particular 1477 certified $(27,2,27)$ and a later run of 1480 stopped inconclusively at that group. We retain the successful proof.

Run `python3 -I -S -B select1486-replay.py` in this directory. Use `--one 27 14 15` for one complete group, `--shard INDEX COUNT` for a subset, or `--setup` to check the sources and roster alone. The driver uses neither a table of inequalities nor the [output receipt](select1486-receipt.txt). The route list chooses which settings to try. All inequalities proposed in floating point must pass an exact rational guard, followed by the directed integer verification of the **whole** angle interval. No failed group contributes partial coverage.

## 5. What can be removed

The receipt contains 79 maximal groups and 4,487 successful terminal panels. It includes **all 49 groups with maximum order 26–28**. Together with the [459 groups at 29–39](one1459-replay.py), this gives a route from order 26 without saved chord tables. The [proof from 40](PM-FROM-40.md) is unchanged. For example $(28,3,26)$ covers orders 27–28, whereas $(27,14,15)$ covers every order from 15 through 27. In the latter group, the original orders have both $\Pi_{14}$ and $\Pi_{15}$. At any later use of $\Pi_h$ we already know $a_h>0$, so no padded zero has supplied a polygon.

Of the 79 groups, 24 had other short proofs. Relative to the [combined 483-group ledger](THROUGH-TWENTY-NINE.md), the 55 additional groups raise coverage from 2,535 to **2,752 of 3,194** original incidences and to **538 of 696** maximal groups. The ledger counts only this common method. It gives no credit for external proof branches below 26. Use `--coverage` for arithmetic on the recorded rosters only.

At order 25, only $(13,14)$ and $(13,15)$ still require other arguments. Both recur at 24, along with $(2,23),(4,21),(12,13)$. At 7–14 this ledger still needs the other methods throughout. A useful next test would be to select an extra interior mark **together** with the vertices when the critical prefix has one label more than the true hull. The obstruction to applying (5) there is the tangent bias of the new edges. An alternative is to retain the vertex prefix and account for that single label in the omitted-column prices. Neither extension is assumed.

Desktop proof receipts are `f6cf3065341244f5` (1477), `b3366791aa08494a` and `9d319274ad864396` (1480), `d5f92637b44b499d` (1483), `5468f4b47fc34ca1` (1484) and `c52cbab34e444cc1` (1486). The earlier diagnostic `0f6ba3f30e8c45c8` also certified $(28,3,26)$, with 112 terminal panels. The distributed setting uses 110. A wide-quotient skip rejects an individual attempt and never certifies it. The standalone audit checked 8,778 distinct retained rational rows from the six jobs, including overlap, and reproduced the 48-leaf $(26,13,14)$ result end to end. The source reconstruction was checked against every executed pair. Independent mathematical review of this argument and its inputs remains open.
