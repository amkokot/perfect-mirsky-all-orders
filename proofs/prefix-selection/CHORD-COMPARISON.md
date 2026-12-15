# A direct comparison with the chord

Research proof for independent review. This is the local part of the ordinary Perfect–Mirsky argument. It works at an arbitrary prefix, even if a permutation typically leaves that prefix. An eigenpair for the average is the only eigenpair used.

The observation is to rotate each good draw back by its own root and **keep the original eigenvector as the reference**. Two identities then do most of the work. The linear part of the logarithm has zero average after subtracting the remainder, because the product of the coordinates is unchanged. The complex second-moment error is exactly a square of the same difference as the real variance. This removes the good-probability estimate, the moving reference, phase interpolation and a separate bilinear Fourier estimate.

## 1. Statement

Let $A=\mathbb E P$ be doubly stochastic, $(Pv)_i=v_{P(i)}$, $Av=\lambda v$, $0<|\lambda|<1$. Sort $a_i=|v_i|$ in decreasing order, normalizing the **first** $h$ coordinates to mean square one. Use prefix means $\langle f\rangle$ and the corresponding norm throughout. Set

$$
V=a_1^2,\quad \rho=a_h>0,\quad Z=\langle a^{-2}\rangle,\quad
x=1-|\lambda|^2,\quad L=h x/|1-\lambda|.
$$

Use a positive lower bound $z\le |1-\lambda^2|/x$ with $z>2$, and write

$$
f=\frac{3.6(1+.07h)}{z(z-1.2)},\qquad F=\frac f{1-f},\qquad
K=10+22(Z-1)+6.9L^2+(2+.56h)F.
$$

Assume $F\le .1$ and the following table applies. Round $V$ up to a row and $Z$ up to a column. Each entry is the required **lower** bound on $h\rho^2$. Dashes are unused.

| $V$ | 1.015 | 1.030 | 1.045 | 1.060 | 1.075 | 1.090 | 1.105 | 1.120 | 1.135 | 1.150 | 1.165 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|1.15|18|20|21|22|23|24|26|28|31|35|40|
|1.20|19|21|22|23|24|26|29|32|37|43|52|
|1.25|20|22|23|25|26|29|33|38|46|57|75|
|1.33|22|24|26|28|32|37|45|58|79|—|—|
|1.40|23|26|29|33|40|50|67|—|—|—|—|

**Claim.** If $\lambda$ lies outside the filled regular $h$-gon, then $h<n$ and
$h(a_h^2-a_{h+1}^2)<K$. In the original scale multiply $K$ by the prefix mean square. We prove this assuming the pair lemma of §5, proved below with [the rational check](guard1300.py).

## 2. Good draws and the exact square

Suppose instead the prefix is full or the squared gap is at least $K/h$. Let $s=\pi/h$, $c=\cos s$, $g=2s$, $a=4\sin^2 s$. Rotate the target plane by the conjugate of the outward normal of a violated side. Denote the rotated target by $\lambda'$ and the rotated arrival vector on the prefix by $X$. Thus $\Re\lambda'>c$, $\mathbb E X=\lambda' v$.

A draw is good if it preserves the prefix, its lifted angles $\arg(X_i/v_i)$ lie in $[-1.22,1.22]$, and they sum to $\pm\pi$. A preserving draw has odd half-turn total modulo $2\pi$. Write $p,q$ for bad and good mass, $\mathbb E_G$ for a conditional good expectation, and $\mathbb E_B$ for an **unconditional** integral on the bad set. Define

$$
Y=\mathbb E_B\|X-v\|^2,\quad
\Gamma=1-\mathbb E\|X\|^2,\quad
\ell=\mathbb E\#\{i\le h:P(i)>h\}/h .
$$

Missing arrivals outweigh incoming ones. With $m=\langle v\rangle$, $M=\langle v^2\rangle$ this gives
$$
\Gamma\ge K\ell/h,\qquad |(1-\lambda)m|\le 2\sqrt V\ell,\qquad
|\mathbb E\langle(Pv)^2\rangle-M|\le 2V\ell .
$$

On a good draw put $\zeta=\exp(\pm is)$ with its own sign and $W=X/\zeta$. Let $b=\mathbb E_G\zeta$, $\mu=\mathbb E_G X$, $w=\mu-bv$. Write $V_G$ for the conditional variance of $X$ and set $D=x-\Gamma-qV_G$. The total variance is $x-\Gamma$. After the within-good part, the remaining nonnegative variance $D$ satisfies
$$
D\le 3Y+1.5p s^2+q\|w\|^2.                                      \tag{1}
$$
Indeed evaluate the variance about $bv$ and use $|1-b|\le s$. All terms multiplied by $q$ are taken as zero if $q=0$, in which case take $b=c$. No estimate divides by a small good mass.

Take two independent good draws, put $I=1_{\zeta_1\ne\zeta_2}$ and use
$$
E'=\|X_2-X_1\|^2,\quad T=\|W_2-W_1\|^2,\quad
J=\tfrac q2\mathbb E_G(E'-aI+40aI|m|^2),\quad
B=q a\mathbb E_G I,\quad U=\tfrac q2\mathbb E_G T .
$$

Since both draws have the same second moment, writing $\omega=\zeta_2/\zeta_1$ and undoing the common normal rotation gives exactly
$$
\langle(P_2v-P_1v)^2\rangle-a I M
=\omega^{-1}\langle(P_2v-\omega P_1v)^2\rangle .                  \tag{2}
$$
The right side has modulus at most $T$. The usual variance decomposition works also with complex squares. The modulus of the residual bilinear variance is bounded by the residual real variance $D$, by taking absolute values on the bad class and between class means. Thus
$$
\begin{aligned}
q(V_G-1+|b|^2)&=J-20 B|m|^2,\\
|(1-\lambda^2-B/2)M|&\le U+D+2V\ell,\\
|1-\lambda^2|\,|M|&\le x-\Gamma+2V\ell .
\end{aligned}                                                    \tag{3}
$$

The pair lemma gives $J\ge0$, $B\le2.4(x-\Gamma)$ and $U\le C_T J+1.5B|M|^2$. Bound the two copies of $|M|$ by the two different lines in (3). Use $\Gamma(x-\Gamma)\le x^2/4$, $\ell\le h\Gamma/K$ and $V\le1.4$. The coefficient of $U+D+2V\ell$ is at most $f$. Therefore
$$
U\le (1+F)C_T J+F(D+2V\ell),\qquad
20B|m|^2/c\le 6.9 L^2\Gamma/K .                                  \tag{4}
$$
For the last estimate substitute the mean bound, use the same product inequality once and $20(2.4)V/(cK)\le6.9$.

## 3. Keep the reference fixed

For $q>0$ put $d=\langle\bar v w\rangle$, $w_\perp=w-dv$. Expanding the norm of $\mu$ and using $\Re b=c$ gives the exact identity
$$
\frac{2|b|^2}{c}\Re d
=-(V_G-1+|b|^2)-\|w\|^2-2\frac{\Im b}{c}\Im(\bar b d).
$$

For each draw the lifted coordinate mean $\langle\log(W/v)\rangle$ is zero in both parts. For $r=W_i/v_i$ and $\gamma=\arg(\zeta/b)$ the half-plane estimate in §4 gives
$$
|\Im(e^{i\gamma}(\log r-r+1))|\le |W_i-v_i|^2/(2\rho^2).
$$
Indeed $|\gamma|\le2s$ and $|\gamma+\arg r|\le 1.22+s<\pi/2$. Multiply by $|b|$ and average. Since $\|v-v/|v|^2\|^2=Z-1$ and this difference is orthogonal to $v$,
$$
|\Im(\bar b d)|\le |b|\big(\sqrt{Z-1}\,\|w_\perp\|+
                \mathbb E_G\|W-v\|^2/(2\rho^2)\big).
$$
The good variance of $W$ is $u=U/q$. Cauchy applied to the covariance of $\zeta,W$ gives
$$
|b|^2\mathbb E_G\|W-v\|^2
\le |b|^2u+(\|w\|+\sqrt{1-|b|^2}\sqrt u)^2.
$$
Write $t=\tan s/(c\rho^2)$ and $k=t(1+t s^2/(1/2-t))$. The contribution of the last expectation to the identity is bounded by
$t(u+\|w\|^2+2s\|w\|\sqrt u)\le k u+\|w\|^2/2$.
The table guarantees $t<1/2$, $k/c<.2$ and $k C_T<.90$.

Multiply by $q$, insert (1),(3),(4) and discard the nonpositive terms in $J$ and $q\|w\|^2$ since $.90(1+F)<1$ and $kF<1/2$. Use $c/|b|^2\le1/c$, $c/|b|\le1$ and $q\|w_\perp\|\le\sqrt{pY}$ by projection of $\mathbb E X=\lambda'v$. It follows that
$$
2q\Re d\le (6.9 L^2+.56hF)\Gamma/K
 +.6 F Y+.3 Fp s^2+2\tan s\sqrt{(Z-1)pY}.                             \tag{5}
$$

Twice the bad contribution to the support excess is $2p(1-c)-\Gamma-Y$. Add this to (5), which is trivial also for $q=0$. The mixed term is at most $.48Y+22(Z-1)p/h^2$ by Young since $(h\tan s)^2/.48<22$. This leaves $(1-.48-.6F)Y\ge .46Y$. Strict exteriority implies
$$
\left(1-\frac{6.9 L^2+.56hF}{K}\right)\Gamma+.46Y
 < \big[\pi^2(1+.3F)+22(Z-1)\big]p/h^2.                           \tag{6}
$$
Now $\pi^2(1+.3F)<10+2F$ on this range. Each leaking draw contributes at least $K/h^2$ to the integrand of $\Gamma$. For each preserving bad draw, $h^2\|X-v\|^2$ is at least $1.30h\rho^2$ if one angle exceeds $1.22$ in absolute value. Otherwise its angles sum to at least $3\pi$ in absolute value, giving at least $9\pi^2\operatorname{sinc}^2(.61)/Z>60$ by weighted Cauchy with weights $|X_i v_i|$ and AM–GM on their reciprocals. Here $\operatorname{sinc}(t)=\sin(t)/t$. The table checks $.46(1.30)h\rho^2>\pi^2+.3+22(Z-1)$. Thus every bad draw pays its share, contradicting (6), also when $p=0$.

## 4. The elementary logarithm estimate

For $|\gamma|,|\gamma+u|<\pi/2$, $r=x e^{iu}$, $x>0$,
$$
\min(1,x)^2 |\Im(e^{i\gamma}(\log r-r+1))|\le |r-1|^2/2.
$$
This is the [half-plane inequality](HALF-PLANE.txt). For completeness set $R=\max(x,1/x)$. Bound the absolute value of
$u\cos\gamma+(1+\log x)\sin\gamma-x\sin(\gamma+u)$ by $(R^2+1-2R\cos u)/2$. At $R=1$ divide by $1-\cos u$. The quotient is $\sin\gamma+\cos\gamma(u-\sin u)/(1-\cos u)$, increasing by $u\sin u\le2(1-\cos u)$ on $[-\pi,\pi]$. The same inequality gives the upper bound at $u=\pi/2-\gamma$, and conjugation gives the other endpoint. At that upper ray the radial derivatives for $x=R,1/R$ are $\sin\gamma/R-1$ and $(1/R-\sin\gamma)/R$. Both are bounded in modulus by $R-\sin\gamma$. Use conjugation again for the other ray. Inside the sector the gradient norms in the $R e^{iu}$ plane are $|R e^{iu}-1|/R$ and $|R e^{iu}-1|/R^2$, strictly smaller than the gradient norm of the bound for $R>1$. A positive maximum of either signed difference is impossible, since the quadratic dominates at infinity.

## 5. The pair lemma

Here $Z_*,V_*,R$ are the column, row and table entry. Set $s_*=\pi/R$, $g=2s$, $s\le s_*$ and $D'=E'-aI+40aI|m|^2$. The assertion used above is
$$
D'\ge0,\qquad a I\le 1.2 E',\qquad T\le C_T D'+3a I |M|^2.       \tag{7}
$$
Only opposite signs require proof. Order them so that the lifted angle differences $u_i$ have mean $g$. Their absolute values are at most $2.44$. Put $w_i=|X_{1i} X_{2i}|$, so $\langle 1/w_i\rangle\le Z$ and $w_i\ge\rho^2$. The next calculation is a shorter form of the [shifted pair argument](SHIFT.txt).

**Two turns.** For $|u|\le2.80$, $|b|\le B_0\le.80$ use
$$
1-\cos u\ge bu-b^2 L_0(B_0)/2,\qquad L_0(t)=1+t^2/12+t^4/(40(1-t^2)).
$$
The positive maximum of $bu+\cos u-1$ is at $\arcsin b$ or an endpoint. Check the endpoint at $.8$ using monotonicity of $2.80 b-b^2/2$. Integrate the arcsine series to bound the interior value, whose coefficients after division by $b^2/2$ start with $1,1/12,1/40$ and decrease. The same proof works through $\pi$ for $B_0\le.70$.

For a mean turn $jg$, apply this line with $b_i=D/w_i$, $D=jg/(Z_* L_0(2j s_*/Z_*))$. Since $g/\rho^2\le2s_*$, the squared chord cost including its nonnegative radial part is at least $j^2 g^2/(Z_* L_0(2j s_*/Z_*))$. At $j=1$ this gives $a\le1.2 E'$. At $j=2$ use $u_i+g$ to obtain
$$
T_+=\|X_2-e^{-ig}X_1\|^2\ge a p_2,\qquad p_2=4/(Z_*L_0(4s_*/Z_*)).
$$
As $T+T_+=2\cos(g) E'+2a$, if $D'\ge ay$ the coefficient $2+(4-p_2)/y$ suffices in (7). Here $0<y\le.1$ is a scalar chosen by the check.

**One long cycle.** In the remaining case $E'<a(1+y)$. The relative permutation $P_1(i)\mapsto P_2(i)$ has a cycle with positive winding, since the total is one. Let $t$ be its omitted fraction. Its reciprocal sum divided by $h$ is at most $Z_*-t/V_*$. Apply the same line on that cycle with $D=(1+y)g$. This forces
$$
t<t_0\quad\text{for}\quad
t_0\ge V_*\left(Z_*-\frac1{(1+y)L_0(2(1+y)s_*)}\right).
$$
Indeed at or above the threshold that cycle alone costs at least $(1+y)g^2$. The check takes a positive upper rounding below $.4$.

Set $Q=1-t$, $d_j$ the Fourier coefficients on this cycle of length $Qh$ in its own order, $a_j=4\sin^2(\pi j/(Qh))$. A prime omits $0,1,-1$. Denote the off-cycle mass and energy divided by $h$ by $V_o,E_o$. Let $\eta=.075$, $d_*=1+1/\eta$, $\epsilon=(s_* /(1-t_0))^2$ and
$$
\beta(t)=2-t-V_*-(1+\eta)V_*t/(1-t)-\epsilon .
$$
Then $a/a_1\le Q^2+\epsilon t$. Indeed the derivative of $\operatorname{sinc}^2(\sqrt x)$ has magnitude at most $1/3$ here, by differentiating the cosine integral for sinc. Apply this to $s^2,(s/Q)^2$ and use $\operatorname{sinc}^2(s/Q)>2/3$. Also $a_j\ge3.7a_1$ on primed modes. Using $V_o\le V_* t$ and
$Q|d_0|^2\le ((1+\eta)V_*t^2+d_*|m|^2)/Q$, Parseval gives
$$
D'\ge E_o+Q\sum'(a_j-a_1)|d_j|^2
       +a_1 t\beta(t)+a(40-d_*/Q^3)|m|^2.                           \tag{8}
$$
Here $a_1/a\le Q^{-2}$ by monotonicity of sinc. These are four nonnegative charges. Take $t_1=t_0$, or reduce it by checking $t\beta(t)>y((1-t)^2+\epsilon t)$ at $t_1,t_0$. Concavity gives the inequality between these endpoints, so (8) implies $t<t_1$.

**The two first harmonics.** Set $q_*=1-t_1$, $H=V_*(1+(1+\eta)t_1/q_*)$, and
$$
A_0=\frac{d_*}{q_*(40-d_*/q_*^3)},\qquad
C_e=\max\{H/\beta(t_1),A_0,1/2.7\}.
$$
The mass outside the two first modes, denoted by $N$, is bounded by $C_eD'/a$ by the last three charges in (8). In particular $|M-2Q d_1 d_{-1}|\le N$.

To distinguish the signs, $T_+=\cos(g)E'+a+2\sin(g)\Im\langle\bar X_1 X_2\rangle$ shows that the signed area divided by $g$ is at least $(p_2-2-y)/2$, using $a\ge g\sin g$. Off-cycle and primed modes contribute in modulus at most $(t_1+1/1.4)y$ to this quotient. Indeed on a cycle of length $l$ the ratio of the absolute sine multiplier to the nonzero energy multiplier is at most $l/(2\pi)$, or $l/(4\pi)$ off the first modes. Use $a\le g^2$ and $1/(2(1-1/3.7))<1/1.4$. Thus $Q|d_1|^2\ge m_0$ where
$$
m_0=\tfrac12\left(1-C_e y+q_*\big[(p_2-2-y)/2-(t_1+1/1.4)y\big]\right)>0.
$$

Put $S=1-s_*^2/6$, $C_m=(1+1/q_*)^2/(4S^2m_0)<3$. The negative first mode costs at most $a C_m |2Q d_1d_{-1}|^2$ in $T$, by the chord bound $g(1+1/q_*)$. By Young this is at most $3a|M|^2+a C_m 3N^2/(3-C_m)$. The positive mode costs at most $a t^2/(q_* S)^2$. The primed multiplier ratio relative to the second charge of (8) is at most $(1+1/\sqrt{3.7})^2/(1-1/3.7)<3.2$. On omitted cycles the nonzero chords have length at least $4/(th)$, so translation costs at most $(1+\pi t_1/2)^2 E_o+aV_o$. The main constant mode costs $aQ|d_0|^2$.

For clarity, let $P=3C_m y/(3-C_m)$. Allocate the preceding costs to the four charges in (8). For the term quadratic in $N$, if $c_i$ are the four charges divided by $a$ and $N\le\sum r_i c_i$ with $r=(0,1/2.7,H/\beta(t_1),A_0)$, use $N^2\le (\sum c_i)\sum r_i^2c_i\le y\sum r_i^2c_i$. The required $C_T$ is therefore the maximum of the earlier far coefficient and
$$
(1+\pi t_1/2)^2,\quad 3.2+P/2.7^2,\quad
\frac{H+t_1/(q_* S)^2}{\beta(t_1)}+P(H/\beta(t_1))^2,\quad A_0+P A_0^2.
$$

This proves (7). The check uses rational upper bounds on $\pi$, $s_*$ and $t_0$ and exact rational tests elsewhere. The estimates improve with $h\ge h\rho^2\ge R$ once the row is fixed. The 49 rectangles have $k C_T<.899$. Run `python3 -I -S -B guard1300.py` next to `prefix1300.cpp`. This is a local theorem. It does not assert that every eigenvector has a prefix meeting the hypotheses.

## 6. The full prefix

At $h=n\ge60$, the following additional sufficient conditions exclude exteriority. Use the same normalized notation and let $a_h/a_1$ be the last radius in the scale with largest radius one.
$$
z\ge12,\quad h(a_h/a_1)^2\ge21,\quad V\le1.25,\quad Z\le1.09.
$$
Indeed $m=0$ by column sums, and $\Gamma=\ell=0$. In the scalar argument take $\eta=d_*=0$ since $Q|d_0|^2\le V_* t^2/Q$ follows directly. Omit the fourth charge. In $f$ drop $1+.07h$, so $F\le1/35$. The three rows $(R,V_*)=(21,1.15),(24.15,1.20),(25.2,1.25)$ cover the possibilities because $h\rho^2\ge21V$. Use $\pi/60$ for $s_*$ in the Fourier and absorption estimates, retaining $\pi/R$ wherever we bound $s/\rho^2$. The check gives $kC_T<.97$, enough since $.97(1+1/35)<1$. The rest of (6) only needs the preserving branch.
