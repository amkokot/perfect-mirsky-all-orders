# The majority vertices can be chosen a definite distance apart

Private research proof for independent review, 15 December 2026. This is a quantitative strengthening of the [double-order stochastic cover](../karpelevic-double-cover-current.md). It uses the radial margin in that result and the elementary log-radius estimate from the [common angular proof](PM-FROM-40.md). It is independent of the project's general ordinary PM calculation.

## Statement

Let $h\ge2$ and let $K$ be a convex polygon of maximum modulus one with $\lambda K\subseteq K$, where $|\lambda|<1$. Write $P_N=\bigcup_{j\le N}\Pi_j$ for the union of the filled root polygons. There exists $\epsilon_h>0$ depending only on $h$ such that
$$
 \text{vertices of }K\text{ covered by }h\text{ disks of radius }\epsilon_h
       \quad\Longrightarrow\quad \lambda\in\operatorname{int}P_{2h}.
$$
For **every $h\ge8$** one can take
$$
                         \epsilon_h=\frac{1}{3000h^3}.
$$
Disk centers are arbitrary. No restriction is placed on other coordinates. Thus an eigenvector of a **row-stochastic** matrix, of any dimension, meeting this covering condition gives an eigenvalue-preserving doubly stochastic realization on at most $2h$ states, using at most three powers of one cycle. Indeed its hull is invariant by the row equations, and any point in a filled polygon is a convex combination of at most three vertices. The same implication holds for all left eigenvectors of doubly stochastic matrices by transposition.

In particular, at every nonunit global boundary point of the doubly stochastic eigenvalue region of order $n\ge4$, every normalized left or right eigenvector has at least $h+1$ pairwise separated **vertices**, where $h=\lfloor n/2\rfloor$ and all pairwise distances exceed $\epsilon_h$. Otherwise a maximal separated set covers the vertices by its disks. The boundary assertion follows from $P_{2h}\subseteq D_n$ by padding. For $n\ge16$ the separation is explicit. This is stronger than counting distinct vertices even for configurations with repeated, nearly coincident or almost collinear marks.

## 1. Near a root, use the angular gaps of the entire hull

Assume $\lambda\notin\operatorname{int}P_{2h}$. It is nonreal by the square $\Pi_4\subseteq P_{2h}$. Write $r=|\lambda|$ and reflect so $0<\theta=\arg\lambda<\pi$. A uniform disk of radius $H>0$ lies inside $K$. Here are details for the constants. Take $a=\min(\theta,\pi-\theta)$, $T_0=\tan(\pi/(2h))$. The radial log of $\Pi_{2h}$ is $T_0$-Lipschitz by its cosine side formula. Since $\pm1$ are vertices, $-\log r\le aT_0$. For $a\le\pi/4$ take even iterates of a unit vertex through index $2(\lceil\pi/a\rceil-1)$. Their angular gaps are at most $2a$, so every support direction sees projection at least $e^{-2\pi T_0}/\sqrt2$. For $a\ge\pi/4$ take the ordinary iterates through $\lceil2\pi/\theta\rceil-1\le7$. The gaps are at most $3\pi/4$ and $r\ge\cos(\pi/(2h))$. Their support is at least $\cos^7(\pi/(2h))\cos(3\pi/8)$. Both estimates exceed $1/6$ when $h\ge8$ (use $T_0<.20$). At smaller $h$ use the smaller of the two positive bounds as $H$.

Suppose the vertices are covered by $h$ disks of radius $\epsilon<H/2$. Each disk covers vertex directions in an arc of length at most $2\arcsin(\epsilon/H)\le4\epsilon/H$. Indeed the directions in one disk are in an open semicircle and two such points on radii at least $H$ have chord distance at least $2H\sin(\Delta/2)$ for their angular separation $\Delta$. The complementary arcs, at most $h$ in number, have total length at least $2\pi-4h\epsilon/H$. Each is inside a gap of the true vertex directions, and several may lie in one gap. Thus the sum of squares of the true gaps $w_i$ obeys
$$
     \sum_i w_i^2\ \ge\ \frac{(2\pi-4h\epsilon/H)_+^2}{h}.            \tag{1}
$$

Now let $\zeta$ have order $q\le h$ and write $\Delta>0$ for the angular distance to it. Equality of arguments is impossible since every nonunit point on that ray is interior to $P_{2h}$ (take an available multiple of order at least 3). Set
$$
 M=q\lfloor2h/q\rfloor,\quad T=\tan(\pi/M),\quad \delta=q\Delta .
$$
Here $M\ge4h/3$: for $q\le2h/3$ use $M>2h-q$, otherwise use $M\ge2q$. For $0<\delta<1$, applying the same polygon slope bound at $\zeta$ gives $r^{-q}\le e^{\delta T}$. Reflect as needed to make the power return positive. At a perimeter point of argument $\gamma$ on a side of outward normal angle $\nu$, the support inequality for its $\lambda^q$ image gives
$$
 \tan(\nu-\gamma)
 \le\frac{r^{-q}-\cos\delta}{\sin\delta}
 \le \tau:=\frac{T e^{\delta T}+\delta/2}{1-\delta^2/6}.             \tag{2}
$$
The log radial function on this side has derivative $\tan(\gamma-\nu)\ge-\tau$ and second derivative at least one. Its increment across an angular gap $w_i$ is at least $-\tau w_i+w_i^2/2$. Summing gives $\sum w_i^2\le4\pi\tau$. The sharper version replaces $\tau$ by $\arctan\tau$: put $\eta=\arctan\tau$. The increment is at least $\log\cos\eta-\log\cos(w_i-\eta)$ since the initial derivative is at least $-\tau$. The tangent bound for the convex function $x\mapsto-\log\cos\sqrt{x}$ at $\eta^2$ gives an increment at least $(\tan\eta/(2\eta))(w_i^2-2\eta w_i)$. This proves
$$
     \frac{(2\pi-4h\epsilon/H)_+^2}{4\pi h}\le\arctan\tau.           \tag{3}
$$
Consequently the covering hypothesis is impossible as $\epsilon\to0$ and $\Delta\to0$ at any such root. The left limit is $\pi/h$, the right limit $\pi/M<\pi/h$.

## 2. Away from the roots, shrink the polygon once

Choose one vertex from each occupied disk and let $K'$ be their convex hull. Every vertex is within $2\epsilon$ of a representative. For any unit normal the two support values differ by at most $2\epsilon$. Since $K$ contains the disk of radius $H$, this gives
$$
   (1-2\epsilon/H)K\subseteq K'\subseteq K,
   \qquad \mu K'\subseteq K',\qquad \mu=(1-2\epsilon/H)\lambda .
$$
Hence $\mu$ has an $h$-state stochastic realization by expressing the images of representatives as convex combinations and padding. No stationarity of the new weights is required.

For $h\ge8$ use $H=1/6$ and $\epsilon=1/(3000h^3)$. Let $p/q_0,p'/S$ be the order-$h$ Farey neighbors of the ray, reflected so $q_0<S$, and let $t\in(0,1)$ measure its fractional distance across that interval. Let $Q=q_0\lfloor h/q_0\rfloor$. The project's [uniform arc argument, (C2)–(C4)](../karpelevic-double-cover-current.md) gives a radial excess of $P_{2h}$ over the stochastic region at order $h$ strictly greater than
$$
 \frac7{285}L,\qquad
 L=\frac{2\pi^2 t(1-t)}{q_0 S}\left(\frac tS+\frac{1-t}Q\right).
$$
This is the sole non-elementary input in the explicit bound. Its radial equation comes from [Kirkland, Laffey and Šmigoc](https://doi.org/10.1016/j.jmaa.2020.124332). Take the nearer endpoint root $\zeta$, of order $q\le h$, so $\Delta=2\pi\min(t,1-t)/(q_0S)$. Since $Q,S\le h$, one has $L\ge\pi\Delta/(2h)$. The excess is at most $r-|\mu|\le12\epsilon$. Therefore
$$
 \Delta < \frac{24\cdot285}{7\pi}h\epsilon <312h\epsilon,
 \qquad \delta=q\Delta <1/(8h).
$$
This is precisely the near-root regime of (3). For clarity, $T\le\tan(3\pi/(4h))<2.5/h$ by $\sin x\le x$ and $\cos x\ge1-x^2/2$. Thus $\delta T<.005$, $e^{\delta T}<1.006$ and $1-\delta^2/6>.999$. Formula (2) gives $\tau<2.6/h$, whereas the left side of (3) exceeds $3/h$. This contradiction proves the explicit result.

For $2\le h<8$ one may instead let $\epsilon\downarrow0$ along a hypothetical failing sequence and take a limiting $\lambda_0$. The shrunken multipliers $\mu$ show that $\lambda_0$ is in the compact order-$h$ stochastic region. A nonunit limit is interior to $P_{2h}$ by the earlier double-order proof for $h\ge4$. For $h=2$ the spectrum is real. For $h=3$ a nonreal pair forces irreducibility, has real part at least $-1/2$ by the trace, and satisfies the two initial triangle side inequalities by stationary circulation and cycle diagonalization. Thus the pair lies in $\Pi_3$, whose nonunit points lie inside $\Pi_6$. A unit stochastic eigenvalue is a root of order at most $h$, by following a maximum-modulus entry along positive transitions. Equation (3) excludes convergence to that root. This gives existence for the six smaller values as well.

## 3. Scope and use

One can keep (3) and the radial margin as separate necessary inequalities on a panel, with its actual distance to the closer root and any available inradius. The uniform constant deliberately discards information. The argument allows arbitrarily many near-coincident vertices and arbitrary interior marks. It gives a necessary separation in any attempted small-order simplification. It neither implies that the separated marks have half-mean turning nor selects a cyclic head.
