# One chord comparison from order 64 to infinity

**Private research proof for checking.** [ONE-PREFIX](ONE-PREFIX.md) gives 64–449. Here we give a self-contained continuation from 450, with the same local [chord comparison](CHORD-COMPARISON.md) throughout. The result is ordinary Perfect–Mirsky, with no conclusion here about HJL or the smaller orders. This route needs no large-order preprint or earlier finite exclusions.

By [FAREY-DIAGONALS](FAREY-DIAGONALS.md), only the smaller denominators $2\le d\le59$ remain. We use **one decreasing lower bound for the radii, valid simultaneously for infinitely many orders**. No state in the angular budget, conditional backward pass or adjacent-break estimate from the finite argument is needed. The key is to count the cuts preserved by the same permutation. Every two consecutive preserved cuts in a window enclose a short invariant block. The angle forces each such block to be expensive. We can therefore give just one cut in the window the benefit of preservation for free.

**Replay.** In this directory run

```sh
g++ -std=c++17 -O3 -fsanitize=undefined -fno-sanitize-recover=all scaled1321.cpp -o /tmp/pm-windows
/tmp/pm-windows
```

[The checker](scaled1321.cpp) reports $615$ closed angular panels, $32{,}960$ grid cells allocated, largest dyadic denominator $1024$. Choices made in searching for a profile carry no proof obligation. Only a final verified inequality is used. For the other inputs use the rational checks linked in the two proofs above. The only pair-lemma rectangle needed here is $V_*=1.15,Z_*=1.165,R=40$ with $y=.065$ in `guard1300.prove`.

## 1. Scale by the last proper cut

Use [ONE-PREFIX §§1–3](ONE-PREFIX.md) at the actual order $n$, with no padding. Put $N=n-1\ge L=449$, $\alpha=p/d+t/(de)$, $M=d\lfloor n/d\rfloor$. On a panel $t\in[t_0,t_1]$ set
$$
m=1-(d-2)/L,\quad b=1+1/L,\quad c=1-5/(Lm)^2,\quad w=\min(t_1,1/2).
$$
Both $M/N,e/N$ lie in $[m,b]$. With $r=|\lambda|$, the polygons give
$$
N^2(1-r)\le X=\frac{2\pi^2}{d^2m^2c}
       \min\{w(d-w),(1-t_0)(d-1+t_0)\}.
$$
Indeed, in the first polygon bound put $M/N=m$ first, then $e/N=m$ by monotonicity. The two envelopes switch at $1/2$. Put
$$
D=2\pi t_1/m,\quad f=\min\{1/m-t_0/(db),(1-t_0)(d-1+t_0)/(dmt_0)\},
$$
omitting the second term for $t_0=0$. In the forward return argument multiply the loss bound by $e/t$ **before** rounding. This gives
$$
T_0=\frac{\pi f/[c(1-dX/L^2)]+D/2}{1-D^2/(6L^2)},\qquad
l=\pi/T_0,\qquad
H=1-\frac{(d-1)X}{L^2}-\max\{bT_0^2/(2dL),D^2/(2L^2)\}.
$$
Thus the angular derivative bound is $T_0/N$. There are $k\ge lN$ hull vertices, all of radius at least $H$. The contradiction is immediate for $l>b$. The checker uses $l\ge.52$, $H\ge.98$, $dX\le14$ or subdivides.

Use $a_1=1$ as in ONE-PREFIX. For every cut $h\ge k$ require
$$
V=1/\operatorname{mean}_{i\le h} a_i^2\le1.15,\quad
Z=\operatorname{mean} a_i^2\operatorname{mean}a_i^{-2}\le1.165,\quad
h a_h^2\ge40.                                                   \tag{1}
$$
Under (1) the cut cannot be full and
$$
h(a_h^2-a_{h+1}^2)<K=11.6+22(Z-1).                              \tag{2}
$$
Here are the constants in the chord comparison. The bounds in ONE-PREFIX §3 give $d|1-\lambda|\ge3.6$ and $z=|1-\lambda^2|/(1-r^2)\ge.314N$. For $d\ge3$ use $d|1-\lambda^2|\ge3.8$. For $d=2$ use $|1-\lambda^2|\ge(1-2X/N^2)\sin(2\pi t/e)$ and $N^2(1-r)/t\le\pi^2/c$. Then $L_{\rm chord}\le 28b/(3.6N)$. With $u=3.6/L+.252b$,
$$
NF\le u/[.314(.314-1.2/L)-u/L]<2.69,\quad
6.9L_{\rm chord}^2+(2+.56h)F<1.6.
$$
The normalized $h\rho^2$ is at least $ha_h^2$. Scaling (2) back can only decrease the required constant.

## 2. Two bounds on one gap

Let $y=h/N\le1$, $G=N(a_h-a_{h+1})$, $P$ the probability of **preservation**, $C$ the expected exit count. Put $\mu=\operatorname{mean}a_i$, $R=\mu\operatorname{mean}(1/a_i)-1$ on this prefix. Work in units $N/\mu$ times the original expected cost. Total angular plus radial cost is at most $Y=Xy$. The radial part is at least $GC/\mu\ge G(1-P)$.

Apply the stopping argument of ONE-PREFIX §5 with truncation $8/h$. Write
$$
v=(\pi T_0y-\pi^2)_+,\quad
j=\left(\pi-\sqrt{vRV}-\frac{\sqrt{(8-\pi)^2+v}-(8-\pi)}2\right)_+,
$$
$$
A=\frac{32/(Ly^2)}{1-32/(Ly)^2},\qquad
B=\left[Y-\frac{1-dX/L^2}{d}\left(\frac{2\pi t_0}{b}(1-D^2/(6L^2))j-yD^2/2\right)_+\right]_+ .
$$
Here $1/\mu\le V$ and $N(\sec(8/h)-1)\le A$. Subtraction from the total budget gives $(G-A)C/\mu\le B$. Hence
$$
(G-A)(1-P)\le B,\qquad G(1-P)\le B_0:=\min(Y,A+B).                \tag{3}
$$
For $G<A$ the first bound is automatic.

Let $\nu$ be a lower bound for $\operatorname{dist}(h\alpha,\mathbb Z)$. As in FAREY-DIAGONALS §2 use the minimum angular cost for a prescribed total, with the common factor $.999$ valid since $\pi/(ha_h)\le\pi/\sqrt{40h}<.033$. Put
$$
T=\frac{.999\cdot2\pi^2}{y(1+R)},\qquad U=2\pi^2/y .
$$
For any $0\le x\le1/2-\nu$ tilt toward the half-turn, stopping there if the true distance is larger than $\nu$ and the half-turn is reached earlier. Write $c_x$ for the scaled minimum cost of the tilt actually used. It is at most $Ux^2$. The new distance is at least $\nu+x$, so preservation costs at least $c_x+T\nu(\nu+2x)$ by subtracting the two calibrated costs. The row equation adds at most $c_x$ to the expected budget. Consequently
$$
(G-Y-c_x)(1-P)+[T\nu(\nu+2x)-Y]P\le0.                            \tag{4}
$$
If $W=T\nu(\nu+2x)-Y>0$, set $D_x=Y+Ux^2$. We have $P<1$, $G\le D_x$ and by (3)
$$
G\le A+B+\frac{B(D_x-A-B)_+}{W+B}.
$$
Indeed for $G>A+B$, $P/(1-P)\ge(G-A-B)/B$, with $B=0$ immediate. Try $x=\min(1/2-\nu,(Y-B)_+/(T\nu))$. Also when $T\nu(1-\nu)>Y$ let $x$ decrease to $(Y/(T\nu)-\nu)_+/2$ and use $D_x$ alone. The tests are optional. Always use (2), which for a floor $a_h\ge z$ gives
$$
G\le\frac{K}{y(z+\sqrt{z^2-K/(Ly)})}.
$$
All these formulas work with upper bounds on $Y,A,B,U,K$ and lower bounds on $T,\nu,z$.

## 3. Pay once per window

At a real location $x$ collect every active cut $k\le h\le n-1$ with
$$
(h-d)/N < x\le h/N .
$$
We may restrict to an initial segment of the active cuts. At most $d$ cuts occur and their residues $q=hp\bmod d$ are distinct. If $y=h/N\in[u,v]$, use
$$
\nu_q=\max\{0,\min(q+ut_0/b,d-q-vt_1/m)/d\}.
$$
Let $g_q$ be the resulting bound on $G$, computing all $d$ even when fewer occur.

For a fixed permutation each pair of successive preserved cuts in this window encloses a preserved block of length $1\le j<d$. The angular mismatch of that block in turns is at least $(1-(d-1)/(Lm))/d$ modulo one. Each arrival has radius at least the window floor $z$. By $1-\cos(2\pi u)\ge8u^2$ for $|u|\le1/2$ and Cauchy, each block costs at least
$$
\frac{8z(1-(d-1)/(Lm))^2}{d^2(d-1)} .
$$
The blocks are disjoint, and the expected angular cost through the last cut is at most $Y/N$, using $Y=Xv$. Therefore
$$
\sum P_q\le 1+\frac{Yd^2(d-1)}{8Lz(1-(d-1)/(Lm))^2}.
$$
By (3), $G_q\le\min(g_q,B_0+g_qP_q)$. Sum these upper bounds by first assigning $\min(B_0,g_q)$ to each cut. Spend the displayed allowance at slopes $g_q$ in decreasing order, up to additional value $(g_q-B_0)_+$ at that slope. This elementary linear maximization gives the window bound $J(x)$, valid also on subsets by adding missing cuts with zero cost.

## 4. A one-dimensional comparison

Seek a decreasing step function $F$ equal to $H$ up to $a=\min(l,1)-d/L$ and constant past 1. The target is $a_i\ge F((i-1)/N)$. On a cell $(x_0,x_1]$ the relevant $y$ lies between $\max(l,x_0)$ and $\min(1,x_1+d/L)$. Use the floor $F(x_1+(d-1)/L)$. For moments take upper averages from zero through the upper end of the $y$ range, rounding that end up to a grid point. The integrands for $R,Z-1,1-1/V$ respectively are
$$
(1-F)^2/F,\qquad (1-F^2)^2/F^2,\qquad 1-F^2.
$$
These are increasing. Left sums through $h$ divided by $h$ are bounded by the integral averages through $h/N$. For the first two bounds expand the product of means about 1 and drop the nonpositive cross term. For full rank add at most $1/L$ times the last integrand value to each corresponding average at the last grid point.

Check (1) on every cell and at full rank. The remaining test, at each grid endpoint $u$, is
$$
\frac1d\int_a^u J(x)\,dx\le H-F(u).                              \tag{5}
$$
Here $J$ is the constant cell bound. Suppose the first failure of the radius estimates occurs at $i>k$. Use only the cuts $k,\ldots,i-1$, so every floor required for pricing them is already available. Each scaled gap occurs on a set of length exactly $d/N$ before $(i-1)/N$. Thus the left side through the first grid point at or beyond $(i-1)/N$ bounds $a_k-a_i$, contradicting (5). This explains why even a bound using later grid entries is noncircular. Full rank is now excluded by the chord comparison.

The checker starts at $F=H$, raises the running loss $H-F$ wherever (5) fails and keeps it nondecreasing. Its final pass recomputes all estimates using that very profile. All divisions round out at scale $10^{12}$. Roots are corrected by integer comparisons. A failure to find a profile leads to subdivision or explicit failure. No limit of the iterations is used.
