# A uniform four-state replacement with arbitrarily many distinct omitted marks

Private research proof, 15 December 2026. This is a worked application of [the sorted-sum criterion](SORTING-THE-DELETED-MARKS.md). The same four scalar weights work in every dimension in the family. The construction permits all coordinates to be distinct, with the omitted coordinates spread over a disk. Both unmixed tests fail on one and the same side.

## Statement

Fix integers $1\le k\le r$. Take $r$ points in each of four groups with respective means
$$
   x=(-8-8i,\ 12-8i,\ 12-3i,\ -38+22i).
$$
Set $C=-50-55i$. In group $j$ the points can move up to distance $1/10$ from $x_j$ along the line parallel to $C i^j$, keeping their mean. The $k$ remaining points have mean $t=22-3i$ and can be **any** points of the closed disk of radius $3/2$ about $t$ with that mean. Center the whole configuration by subtracting its mean, obtaining $z$ in dimension $n=4r+k$.

For every doubly stochastic matrix with $Az=\lambda z$ one has
$$
             |\Re\lambda|+|\Im\lambda|\le1.
$$
Hence $\lambda$ has a four-state cyclic realization. The allowed orders include 5 and every integer from 17: the intervals $[4r+1,5r]$ meet or adjoin successively from $r=4$ on. One can choose all labels distinct, for instance by symmetric small steps along each group line and a small regular $k$-gon about $t$ when $k\ge2$. The assertion is conditional on the specified shape of the eigenvector. There are also nonreal realizations for each shape. With $V=[\Re z,\Im z]$ and $J=\left(\begin{smallmatrix}0&1\\-1&0\end{smallmatrix}\right)$, use $\mathbf1\mathbf1^T/n+\epsilon VJ(V^TV)^{-1}V^T$ for sufficiently small $\epsilon>0$. This is positive and doubly stochastic and sends $z$ to $i\epsilon z$.

## Four calculations

Work with uncentered marks $v$ for the prices. Translating all coordinates shifts the plane intercepts to give the same prices. The first Fourier sum of the four group means is $C$. Choose the rescaled planes
$$
     s_j=(1+i)i^j C,\quad h=(800,1120,-500,880),\quad
     p(v)=\max_j(s_j\cdot v-h_j).
$$
At the means the prices are $w=(0,100,125,3000)$. The array $h_j+w_i-s_j\cdot x_i$ is
$$
 \begin{pmatrix}0&0&550&6300\\2000&0&0&8000\\300&500&0&0\\0&2200&2250&0\end{pmatrix}.
$$
The two tied maximizing planes remain tied on each specified group line since $s_j-s_{j-1}$ is perpendicular to $Ci^j$. As $|s_j|<106$, the other slacks stay positive and $|p(v)-w_j|\le10.6$ in that group. At $t$ the four plane values are $(-375,1175,75,-3175)$. Throughout its disk the winning plane is still number 1, so the omitted prices sum to $1175k$.

Put $u=5r/(4r+k)\in[1,5/4)$, so that the mean removed is $(1-u)t$ and $U=kut$. For side $l$ use $Y_l(v)=((1+i)i^l t)\cdot v$ and the four weights
$$
                \beta=(10,25/11,15,100).
$$
After the translation and positive rescaling, test (2) reads
$$
 S_k\big((\beta_l Y_l(v)-p(v))_v\big)
   \ \le\ k\big(493\beta_l D_l-1175\big),\qquad
 D_0=D_3=1,\quad D_1=D_2=2u-1\ge1.                              \tag{1}
$$
Indeed $|t|^2=493$ and $Y_l(t)=493$ on the two incident sides and $-493$ on the other two. Thus $u$ enters only through the lower bound $D_l\ge1$.

The following entries are exact or rounded outwards. The second column is the least gap $\min_j[\beta_l(493-Y_l(x_j))+w_j-1175]$. The third column bounds its possible decrease at a perturbed head point by $(32\beta_l+106)/10$. The last column bounds the absolute change of an omitted score from its mean by $\tfrac32|\beta_l(1+i)i^l t-s_1|$.

| side | least gap at the means | head error at most | omitted error at most |
|---|---:|---:|---:|
| 0 | 1450 | 43 | 353 |
| 1 | $600/11$ | 18 | 236 |
| 2 | 940 | 59 | 842 |
| 3 | 5425 | 331 | 4623 |

On sides 0 and 3 every omitted score strictly exceeds every head score, and the sum of omitted scores equals the right side of (1). On sides 1 and 2 every head score is strictly below $493\beta_l-1175$ by the second and third columns. Each omitted score is also below that threshold: the difference at the center is $986\beta_l$, larger than the last column. This proves (1).

## Why both inputs matter

On side 1, selecting any $k$ points of group 3 gives an average projection of at least $1272-32/10$, whereas $493(2u-1)<740$. Hence the unpriced subset-sum test fails. The price-only test fails too, since group 0 offers $k$ points of price at most $10.6$ versus the omitted mean price $1175$. The mixed test succeeds on the same side by charging the high projection its high price.

The order-five example in [the earlier deletion note](PAYING-FOR-INTERIOR-MARKS.md) is $r=k=1$. The argument above uses no enumeration of the vertices of a price section. The positive margins also allow small changes in the means, with the tied group lines recalculated from the new Fourier sum and with centering repeated. For fixed $r,k$ the strict comparisons persist by continuity. The prescribed directions for spread within a head group remain a genuine restriction.
