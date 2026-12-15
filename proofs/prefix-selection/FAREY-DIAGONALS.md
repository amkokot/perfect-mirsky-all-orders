# A summable bound over Farey diagonals

**Research result for independent review.** On a noninitial Farey sector with denominators $d<e$ in order $n$, there is no eigenvalue outside $U_n$ whenever
$$
\boxed{d\ge60,\quad n\ge365.}
$$
Another sufficient condition is $d\ge182$ in any order. The sharper table below covers **3,608,284 of 4,602,722** noninitial incidences at 64–449, removing 61,119 of the 98,804 interval representatives from the [one-prefix calculation](ONE-PREFIX.md) if desired. Neither a large-order theorem nor any earlier finite exclusion is required.

The new step is arithmetic. A cut at rank $h$ has a nearest winding. Expand the pair of integers in the basis of the two neighboring Farey rays. On each diagonal of constant sum of the unsigned coefficients there are at most two ranks, and if both occur their sum is $d+e$. This makes the inverse-square cost summable **before choosing the order or the angle**. No state propagation, bin path, conditional descent or angular panel subdivision is used here.

## 1. Uniform setup

Use the elementary reduction and starting geometry of [ONE-PREFIX §§1–2](ONE-PREFIX.md) at the actual order. Write
$$
q=e/d>1,\quad m=\lfloor n/d\rfloor,\quad r=\min(q+1,m+1),
\quad p=\max(.95,.99mq/(m+q)).
$$
The integer $m$ is either $\lfloor q\rfloor$ or $\lceil q\rceil$. Write $\alpha=b/d+t/(de)$, and denote the right ray by $c/e$ with $cd-be=1$. Suppose $\lambda$ is exterior on this ray, $0<t<1$. The polygon loss $E=1-|\lambda|$ satisfies
$$
E\le\frac{2\pi^2(1.002)}{d^3} w,\qquad
w=\min\{t/(mq),(1-t)/q^2\}\le\frac1{q(m+q)}.                    \tag{1}
$$
This uses only $d\ge60$ and the polygons of orders $md,e$.

The maximum mark has modulus one. Its first $d$ iterates have largest angular spacing at most $4\pi/d$. Projection gives a support lower bound $1-(d-1)E-2\pi^2/d^2$, hence every vertex has squared modulus at least $1-60/d^2$.

There are at least $pd$ vertices. Indeed scale the two log radial derivative bounds by $d/\pi$. With $B=1-t+t/q$ their upper bounds are
$$
1.01(1/m+t/q),\qquad 1.01(B+(q-1)w/B).
$$
Use $dE,(e-d)E\le19.8/d^2$ and both return angles at most $2\pi/d$, so the Taylor and Bernoulli factors together are below $1.01$. The expression $B+(q-1)w/B$ is convex before $t=m/(m+q)$ and decreasing afterwards. At zero it is one. At the join its excess over one is
$$
(q-1)\left(\frac1{q^2+m}-\frac m{q(q+m)}\right)
\le\frac{(q-1)^2}{q(q+1)(q^2+1)}\le .04 .
$$
For the last inequality put $u=q-2\ge-1$ and expand $u^4+9u^3+6u^2-u+5\ge0$. The half-gap count $\pi/\tau$ now gives both terms in $p$. Also $p/r\ge.33$. For $m=1$ use $.95$. Otherwise use $mq/((m+q)(1+\min(m,q)))\ge1/3$ by $m-1<q<m+1$.

## 2. A single cut

Continue so long as every squared radius in the current prefix is at least $.585$, starting at $\lceil pd\rceil$. All radii are in the original scale in this argument. For $h\ge pd$, the mean square $S$ is at least
$$
.585+.33(1-60/d^2-.585)>1/1.4 .
$$
The Kantorovich bounds, obtained by averaging $(x-l)(1-x)\ge0$ after division by $x$ for $l\le x\le1$, give
$$
Z=S\operatorname{mean}a_i^{-2}\le1+.415^2/(4\cdot.585)<1.075,\qquad
LQ/h^2\le1.019
$$
where $L=\sum_{i\le h} a_i$, $Q=\sum_{i\le h}1/a_i$. Consequently the [chord comparison](CHORD-COMPARISON.md) applies. In its notation $h\rho^2\ge .585h V$, sufficient in the 1.075 column since $h\ge57$ (use $V\ge1.33$ for the last row). The chord estimates $d|1-\lambda|\ge6$ and $d|1-\lambda^2|\ge3.8$ follow from the two angular distances in ONE-PREFIX §3. Hence its $L_{\rm chord}\le6.6/d$, $z\ge.095 d^2 q(m+q)$, $h/z\le.176$, $F\le.33h/z^2$, and $K<11.8$. Thus $h$ cannot be full, and at a proper cut
$$
\Delta_h=a_h^2-a_{h+1}^2<11.8/h .                                  \tag{2}
$$

There is a complementary estimate depending on $\nu=\operatorname{dist}(h\alpha,\mathbb Z)>0$. Use **the same minimum-cost angular allocation on both sides**. For a prescribed total $y\in[0,\pi]$ in radians let $C(y)$ minimize $\sum a_i(1-\cos u_i)$ over principal deviations with absolute sum at least $y$. Its minimizers may be taken as $u_i=\arcsin(k/a_i)$ where $\sum u_i=y$ and $0\le k\le y/Q$. Indeed these tangents support $1-\cos u$ through $\pi$ on the positive side, since $k/a_i\le\pi/(h\sqrt{.585})<.073$ and $1-\cos\pi=2$. Use them on absolute deviations. Differentiating gives
$$
C'(y)=k\ge .999 y/Q,\qquad C(y)\le y^2/(2Q).
$$
For the first bound $\sin u_i/u_i\ge1-.073^2/(6(1-.073^2))>.999$ by $u_i\le\tan u_i$. For the other use reciprocal allocation.

Put $A=ELQ/(.999\cdot2\pi^2)$. If $A<\nu(1-\nu)$, tilt the original prefix by $2\pi x$ toward a half-turn, using a minimizing allocation, with $0\le x\le1/2-\nu$. The expected tilted cost plus radial loss is at most $EL+C(2\pi x)$ by the row equation. On preservation the tilted cost is at least $C(2\pi(x+\nu))$. The difference of the two $C$ values exceeds $EL$ when $2x\nu+\nu^2>A$. On breaks the missing minus incoming radius is at least $g_h=a_h-a_{h+1}$. Thus $g_h\le EL+C(2\pi x)$. Let $x$ decrease to $(A/\nu-\nu)_+/2$, using zero directly if permitted. We obtain
$$
\Delta_h\le 2hE+\frac{\pi^2}{h}(A/\nu)^2.                         \tag{3}
$$
Subtracting before estimating matters when the tilt is large and $\nu$ tends to zero.

## 3. The arithmetic core

Take an integer $l$ closest to $h\alpha$. Since the adjacent rays form an integer basis, the coordinates of $(h,l)$ have opposite signs or one vanishes. Two strictly positive coefficients would give $h\ge d+e$. Hence, up to simultaneous sign,
$$
(h,l)=j(d,b)-k(e,c),\qquad j,k\ge0.
$$
Write $s=h/d=|j-qk|$ and $V_0=jm+kq^2$. There is **no cancellation** in
$$
d\nu=jt/q+k(1-t)\ge w V_0,\quad
A\le1.023 w s^2/d,\quad A/\nu\le 1.023 s^2/V_0.                     \tag{4}
$$
We used $1.002\cdot1.019/.999<1.023$. As $r^2\le2q(m+q)$, $A\le 2.046/d\le.0341$. Whenever $1.065s^2<V_0$, the tilt condition holds. For $\nu\le.037$ use $1.023/1.065<1-.037$ and otherwise use $.037(1-.037)>.0341$. Combining (2) and (3),
$$
\Delta_h\le 2hE+\frac{P(j,k)}d,\qquad
P(j,k)=
\begin{cases}
\min(11.8/s,10.4s^3/V_0^2),&1.065s^2<V_0,\\
11.8/s,&\text{otherwise}.
\end{cases}
$$

Retain every pair with $p\le s<r$, discarding $k=0,j>m$ and $j=0,k>1$. Summing through any proper cut gives the following sufficient condition for the squared floor to persist:
$$
\frac{60}{d}+\frac{19.8(r^2-p^2)}{q(m+q)}+
\sum_{j,k} P(j,k)<.415d .                                           \tag{5}
$$
Indeed $\sum 2hE\le E d^2(r^2-p^2)$. The starting loss is at most $60/d^2$. Thus (5) inductively carries the proof to $h=n$, which the chord comparison excludes.

**Pairing.** Fix $J=j+k\ge1$. Since $s=|J-(1+q)k|<1+q$, only the two neighboring integers to $J/(1+q)$ can occur. Their positive distances sum to $1+q$ if both occur. In particular the sum of their cubes is at most $(1+q)^3$. Also $V_0\ge J\min(m,q^2)$. For any $T$ with $(T+1)\min(m,q^2)>1.065r^2$ the tail of (5) after diagonal $T$ is bounded by
$$
\frac{10.4(1+q)^3}{T\min(m,q^2)^2}.
$$

## 4. Checking (5) in one real variable

Use $q\in[a,b]$ and $m$ fixed. The following entries are sufficient lower bounds on $d$, first for $m=\lfloor q\rfloor$ and second for $m=\lceil q\rceil$. Integer $q$ is impossible by coprimality.

| $q$ | floor | ceiling |
|---|---:|---:|
| 1–1.2 |182|122|
| 1.2–1.4 |142|116|
| 1.4–1.6 |118|112|
| 1.6–1.8 |99|112|
| 1.8–2 |88|109|
| 2–2.5 |104|80|
| 2.5–3 |73|80|
| 3–3.5 |77|68|
| 3.5–4 |64|69|
| 4–4.5 |68|60|
| 4.5–5 |60|61|
| 5 and above |60|60|

For $q<20$, [diagonal1306.py](diagonal1306.py) verifies the table by rational arithmetic on 174 intervals with $T=100$. Take the lower $p$, upper $r$, lower $V_0$ and both extremes of $|j-qk|$ clipped to the allowed range. For the cubic price use the upper $s$. If the second branch is possible, also take the maximum with $11.8/\max(s_{\min},\sqrt{V_{0,\min}/1.065})$, rounding the square root down. The common cap $11.8/s_{\min}$ always applies. Only the ratio varies. The test at the lower $d$ suffices for all larger $d$.

For $q\ge20$, put $a=q+1$. The middle term of (5) is at most
$19.8(1.05^2-(.99\cdot19/39)^2)/1.95$.
Every price is at most $13.4s^3/V_0^2$. For $0<J<a$ the $k=0$ sum without this factor is at most $(m+1)/(2m)\le10/19$. For $k=1$ use $\sum_{1\le J<a}(a-J)^3/q^4\le a^4/(4q^4)$.

Group the rest by $ia\le J<(i+1)a$, $i\ge1$. Now $V_0=mJ+k(q^2-m)\ge i q(q+m)>1.065a^2$, so the factor is only 10.4. The sum of cubes in this group is at most $a^3(a/2+2)$. Indeed sum the decreasing function $(a-x)^3$ and the increasing function $x^3$ over unit-spaced points in $[0,a)$, bounding each by its integral plus one endpoint value. Sum $i^{-2}$ to bound the remaining price by
$10.4\cdot1.65\cdot1.05^3\cdot.625/1.95^2$.
These three estimates plus $60/d\le1$ total less than $.415\cdot60$.

Finally if $d\ge60$ falls short of a listed threshold $D>60$, then $n<(m+1)d\le(m+1)(D-1)\le365$. This proves both opening claims. Run `python3 -I -S -B diagonal1306.py` for the one-variable check and the independent census. The local chord lemma and its rational constants remain inputs. This is a simplification of ordinary PM on the specified sectors and makes no claim about unrestricted HJL.
