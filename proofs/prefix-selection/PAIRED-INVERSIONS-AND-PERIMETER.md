# A failed cyclic swap costs two matched edges

This strengthens the [angular matching proof](ANGULAR-MATCHING-WITH-ARBITRARY-TAILS.md). The resulting perimeter proof covers every order from **18**, with a hand argument from **32**. At 17 the short calculation leaves one sector, $(2,17)$. The unrestricted theorem has separate proofs.

## Two edges before one can get stuck

For a polygon traversed in increasing polar angle, suppose the tangent bias relative to the radial tangent lies in $[-b_-,b_+]$ as in the matching lemma. Write $a=\pi/2-b_--b_+>0$. The same bias bounds hold for any forward chord relative to the tangent at the **angular midpoint of its lifted arc**. Indeed the log radial derivative lies in $[-\tan b_+,\tan b_-]$. For endpoints of radii $r,R$ separated by $2u$, the signed tangent of the chord bias is
$$
     -\tanh\!\left(\tfrac12\log(R/r)\right)\cot u .
$$
For $u<\pi/2$ use the derivative bounds on the short arc and $u\cot u\le1$. For $u>\pi/2$ traverse the complementary short arc in reverse, changing both signs. The half-circle case is immediate. The statement applies to chords with nonzero length; equal marks can be treated by continuity.

Fix a side normal $\phi$ and lift each assignment into the bands $[\gamma_i+\phi-\pi,\gamma_i+\phi+\pi]$. Uncross any adjacent inversion whose chord dot product is nonnegative. The swapped entries stay in the bands and the index potential from the matching lemma strictly decreases. If we cannot reach a shift, the remaining inversion has negative dot product. Write $u,v$ for the two signed principal mismatches. The difference of the two chord-midpoint angles, after rotation, is **exactly $(u+v)/2$**. With the chord bias bounds a negative dot product therefore requires $|u+v|\ge2a$. This restricts two matched edges simultaneously, and needs no assumption that all the other mismatches are small.

Put $s=|u+v|$. If $s\le\pi$, then $\cos u+\cos v\le2\cos(s/2)$ by the addition formula. If $s\ge\pi$, $u,v$ must have the same sign (apart from harmless endpoints), so $\cos((u-v)/2)\ge0$ and the sum of cosines is nonpositive. With minimum modulus $v_0$ all such pairs cost at least $8v_0^2\sin^2(a/2)$ in squared move. Thus in (1) of the matching theorem one can replace 4 by **8**. Starting from a hypothetical winning assignment, all the swaps weakly increase its score. Every terminal obstruction that pays enough rules it out, and a terminal shift already satisfies the polygon side. This proof also yields a four-label test without regularity: every superior assignment must allow a terminal adjacent inversion with negative chord dot product and two-row squared move below the entire side budget.

## From 32 by hand, from 18 with the geometric check

Repeat (1) and the one-sided return bound of [the perimeter note](PERIMETER-FROM-NINETEEN.md). For $n\ge32$, the five rows below ensure $H\sin(a/2)>\pi/(2\sqrt{2n})$ by substitution. With the doubled pair price this suffices.

| $d$ | minimum $M,e$ | lower $H$ | upper $\tau$ |
|---|---:|---:|---:|
| 2 | 31 | .693 | .155 |
| 3–5 | 28 | .745 | .232 |
| 6–9 | 24 | .805 | .272 |
| 10–13 | 20 | .808 | .332 |
| 14 and above | 17 | .786 | .397 |

In the finite check the remaining angular mismatches have total absolute value at least $|\pi-s|$ since all rotated phases have product $-1$. Their reciprocal weight sum divided by $n$ is at most $Z-2H^2/n$, omitting the two distinguished terms. For $s\in[2a,\pi]$ add the Cauchy price $\operatorname{sinc}^2(Y/2)(\pi-s)^2/(Z-2H^2/n)$ on the $n^2$ scale, where $Y$ is any bound for a single mismatch in a winning assignment. One may use $Y=\pi$ or any $Y$ for which $4nH^2\sin^2(Y/2)$ already reaches the entire budget. For $s\ge\pi$ the pair alone costs $4nH^2$. The numerical inequalities keep the old one-edge proof as an alternative. To strengthen an inscribed disk at small orders, take the orbit of a unit vertex for up to $3n$ steps. For each of 96 support-direction intervals project every orbit point, charging the entire possible angular error in that interval and in the Farey panel. The maximum over points and minimum over directions bounds the disk in the entire hull. This uses only $r\ge1-E$ and a lower Taylor bound on cosine, and may be skipped. No head-shape or permutation census is involved.

Run `python3 -I -S -B paired1461-replay.py` here. It checks the hand table, inserts the two short refinements into the previously distributed source, verifies its hash, and tests all 3,194 original sector instances. The standalone run passed 3,108, including every sector at 18–39. From 32 the hand argument suffices on its own. The separate [whole-witness proof from 29](ONE-CHORD-TEST-FROM-TWENTY-NINE.md) does not assume convex position.

## A sharp limitation on paying for a tail by radial separation alone

The gap $v(v-t)\ge(1-\cos(\pi/m))S$ for arbitrary leaking assignments in the matching lemma can be attained even with almost evenly spaced unit marks and just one tail. For even $m$ take $\phi=(m-1)\pi/m$, and for odd $m\ge5$ take $\phi=(m-2)\pi/m$. Both are nonreal side normals of order $2m$. Use the $m$ distinct head marks $1,e^{i\phi},\ldots,e^{i(m-1)\phi}$ and one tail $t e^{im\phi}=-t$. Send each head to the next mark, the last head to the tail, and the tail to the first head. The normalized head score on that side is exactly $(m-1+t)/m$. Its threshold is precisely $t=1-m(1-\cos(\pi/m))$ whenever this lies in $[0,1]$. The maximum angular gap is at most $4\pi/m$: for even $m$ the even powers cover a half-circle grid and the odd powers interlace the opposite half (largest gap $3\pi/m$); for odd $m$ the even powers alone leave gaps of at most $4\pi/m$. Thus even a near-circular hull with equal head radii cannot give a stronger *uniform assignment* threshold. This permutation is an obstruction to a termwise bound. The head and tail need not be an eigenvector. The additional column and eigen-equation information in [the convex extension test](PAYING-FOR-INTERIOR-MARKS.md) is consequently material.
