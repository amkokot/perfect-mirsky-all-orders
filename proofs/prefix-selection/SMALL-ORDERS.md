# One cut argument through the thirties

**Research proof for review.** Write $\Pi_j$ for the filled convex hull of the $j$th roots of unity and $\mathcal D_n$ for the real doubly stochastic matrices of order $n$. The argument below, combined with [the proof from 40](PM-FROM-40.md), gives the computer-assisted claim
$$
\bigcup_{A\in\mathcal D_n}\sigma(A)=\bigcup_{j\le n}\Pi_j,\qquad n\ge32 .
$$
For $32\le n\le39$ this uses only parts A and B of that proof, the refinements below and the finite checks linked here. Older order-specific certificates play no role in this range. The lower-order counts indicate how much of those earlier proofs can be set aside by this method. The results here concern ordinary Perfect–Mirsky. There is no HJL replacement assertion.

**The idea.** Sort the moduli of an eigenvector. The same row equation pays for every gap and every phase error. A large gap keeps a prefix nearly invariant. This gives another phase test on the interval between that prefix and any later one. At near-integral turns use a different consequence of the row equation. The imaginary part measures the imbalance between the two signs of the lifted angle. Bounding that imbalance strengthens the chord estimate precisely where the loss of radius would otherwise stop the induction.

For a first reading, use A1–A3 of the linked proof, §1 below, then B1–B3 there and §2 here. Section 3 gives the finite changes to B, §4 sharpens the starting geometry and §5 describes the induction. [The forest lemma](FOREST.md) and [the last-row exclusion](LAST-DESTINATION.md) are independent directions for the lower orders.

### What the checker covers

One group fixes the two Farey denominators and $\lfloor n/d\rfloor$. One incidence means one such sector at one original order, after reflection. Only the noninitial sectors need to be counted. In particular these are neither permutation counts nor independent numerical eigenvalue tests.

| Order | Covered | Order | Covered | Order | Covered |
|---:|---:|---:|---:|---:|---:|
| 7 | 0/8 | 18 | 2/50 | 29 | 111/134 |
| 8 | 0/10 | 19 | 4/59 | 30 | 131/138 |
| 9 | 0/13 | 20 | 6/63 | 31 | 150/153 |
| 10 | 0/15 | 21 | 10/69 | **32** | **161/161** |
| 11 | 0/20 | 22 | 13/74 | 33 | 171/171 |
| 12 | 0/22 | 23 | 21/85 | 34 | 179/179 |
| 13 | 0/28 | 24 | 28/89 | 35 | 191/191 |
| 14 | 0/31 | 25 | 40/99 | 36 | 197/197 |
| 15 | 0/35 | 26 | 56/105 | 37 | 215/215 |
| 16 | 0/39 | 27 | 71/114 | 38 | 224/224 |
| 17 | 1/47 | 28 | 86/120 | 39 | 236/236 |

The base replay covers **all 399 groups meeting orders 32–39**, representing 1,574 incidences in those orders. The same run at smaller orders and two optional refinements bring the total to 437 of 696 groups, or 2,304 of 3,194 incidences. At 31 the remaining pairs are $(3,29),(11,21),(16,19)$. The last is one group across 19–31. Removing it would simplify thirteen orders at once. The limited screening below 30 intentionally uses shorter searches. In particular, a zero in this table means the present method did not replace any whole noninitial sector there. All earlier evidence remains separate.

Run `python3 -I -S -B small1421.py` in this directory with a C++17 compiler supporting signed 128-bit arithmetic and undefined-behavior checks. The [driver](small1421.py) builds [one kernel](prefix1421.cpp), verifies the [new](guard1421.py) and [inherited](guard1376.py) tables against the sources, enumerates the roster in two ways and checks every unresolved group against [the ledger](open1421.txt). The old guard also needs [prefix1376.cpp](prefix1376.cpp). Use `--setup` for a short smoke test including both delicate groups at 32, or `--upper` for just the groups ending at or above 32. The latter includes any smaller orders reached by padding in those groups. `--lower` checks the other groups.

Each entry in the ledger gives $N,d,e$ and the left endpoint index of the first unresolved dyadic panel of the entire group. This is a conservative list. The checker stops searching that group there. A failed bound supplies no evidence for a counterexample.

## 1. Two preserved cuts give one more angular test

Use A1–A6 and B1–B5 of [the proof from 40](PM-FROM-40.md). We give all changes below. The basic accounting rule is that the radius missing from a prefix is the amount still available after paying for its angular mismatch. We can use the unused amount at one rank as the **starting amount for the following interval**. This works even if the positions carrying the eigenvector have no symmetry.

Write $a_i=|v_i|$ in decreasing order, $a_1=1$, $Av=\lambda v$, $\lambda=r\exp(2\pi i\alpha)$, $1-r\le E$. Use the Birkhoff law $A=\mathbb E P$. In the notation of A3, $g_h=a_h-a_{h+1}$, $p_h$ is the probability of breaking the first $h$ positions and
$$
R_h=\mathbb E\sum_{i\le h}(a_i-a_{P(i)})
=(1-r)L_h-U_h\ge p_h g_h.
$$
Here $L_h=\sum_{i\le h}a_i$ and $U_h$ is the cumulative angular cost from A3. Each draw's missing mass is nonnegative. At the final cut put $R_h=p_h=0$.

Suppose a reference gap $g_k>l>0$ has been singled out, and $R_k\le B_k<l$. Put
$$
b_0=1-B_k/l,\qquad j=h-k>0,\quad I=(k,h],\qquad D=B_k+Ej(1-l).
$$
Cut $k$ is preserved with probability at least $b_0$. For every later cut the same number $D$ bounds the **sum**
$$
R_h+(U_h-U_k)=R_k+(1-r)\sum_{i\in I}a_i\le D.             \tag{1}
$$
This strengthens the individual $R_h$ bounds in A5 for the adjacent-break price and in A3 for the break-probability cap. Leave the normalized stopping bound in A5 unchanged.

On preserving both cuts a draw permutes $I$, so its absolute sum of principal mismatches on $I$ is at least $\nu$ turns, with $\nu$ a lower bound for $\operatorname{dist}(j\alpha,\mathbb Z)$. As in A3 the endpoints suffice since $j\le N<d+e$. Suppose a nonnegative angular price on $I$ costs at least $q$ then, and its expectation plus $R_h$ is at most $D'$. If $b_0 q>D'$, a final cut is impossible. At a proper cut the same strict test gives
$$
p_h\ge b_0-D'/q,\qquad g_h\le D'/b_0.                  \tag{2}
$$
Indeed at least $b_0-p_h$ of the draws preserve both. On the event of preserving $k$, each draw pays either $q$ in angle or at least $g_h$ in missing radius. This proves both conclusions with no independence assumption.

Two choices of price are useful. Let $z>0$ be a floor at $h$.

* Without tilt take $D'=D$ and $q=jz(1-\cos(2\pi\nu/j))$. Reduce absolute angles to total $2\pi\nu\le\pi$ and average pairs. This only decreases the sum of costs by the cosine addition formula. The checker uses $1-\cos t\ge(t^2/2)(1-t^2/12)$.
* For a tilt of up to $x$ turns toward the half-turn, $0\le x\le 1/2-\nu$, put $Q=\sum_{i\in I}1/a_i$ and $W=1+(j-1)z/(1-l)\le Qa_h$. Allocate the tilt proportionally to $1/a_i$, stopping at the half-turn. The row equation cancels the sine terms, so $D'=D+2\pi^2 x^2/Q$ works. Take
$$
b=\min(\nu+x,.69W/(2\pi)),\quad \beta=2\pi b/W,\qquad
q=\frac{2\pi^2}{Q}\left(2b(\nu+x)-\left(1+\frac{\beta^2}{12(1-\beta^2)}\right)b^2\right).
$$
This is (1) of A3 applied on $I$ with $\beta\le.70$. In the comparison and probability bound cancel $2\pi^2/Q$ and use the upper bound on $Q$ from the floors. For the gap cap use $1/Q\le(1-l)/j$.

The same calculation at $k=0$ uses $b_0=1$, $l=B_0=0$ and $D=E L_h$. In the scaled comparison use the A6 bound for $L_hQ$. When $hz<4.5$ use this test or the untilted small-radius test in A3 or a successful interval test. Carry a direct gap cap forward and discard bin history there. A nonpositive floor or $z<.005$ stops the attempt.

### How to start the interval

Always $B_k=kE$ is available. If $kz_k\ge4.5$, with $z_k$ the floor at $k$, take
$$
B=\pi/(kz_k)\le .70,\qquad \sigma=1-\frac{B^2}{12(1-B^2)},\qquad \eta=2\sigma-1.
$$
For this paragraph let $\nu$ refer to rank $k$, $Q=\sum_{i\le k}1/a_i$, $T\ge L_kQ$. Denote the minimum angular cost from (W) in A3 at unit weights by $C$. Its derivative is at least $\eta\,4\pi^2 y/Q$ at $y\le 1/2$, since the minimizing angles are at most $\arcsin B\le B/\sqrt{1-B^2}$ and $\sin u/u\ge 1-u^2/6$. Retain $R_k$ in the derivation of (W), before replacing it by $p_k g_k$. Thus
$$
R_k \le E L_k-[C(\nu+x)-C(x)]+p_k C(\nu+x).
$$
Using $p_k\le R_k/l$, $Q\ge k$ and $C(y)\le 2\pi^2 y^2/Q$ gives another valid bound
$$
B_k=\frac{[ET-2\pi^2\eta\nu(\nu+2x)]_+}
{k[1-2\pi^2(\nu+x)^2/(kl)]}
$$
whenever the denominator is positive. Take the minimum over successful trials. If $B_k\ge l$, simply skip the two-cut test.

### A second initial radius bound

Write $\alpha=p'/e-(1-t)/(de)$ as in A1, so $p'd\equiv1\bmod e$. Project the first $e$ iterates of a unit mark. Consecutive labels in the unperturbed grid differ by $d$ or $d-e$. After perturbation the smaller spacing is $2\pi t/e>0$, so the order is unchanged, and the larger spacing is
$$
2\omega=\frac{2\pi}e\left(1+\frac{(e-d)(1-t)}d\right).
$$
In each direction some iterate projects to at least $(1-(e-1)E)(1-\omega^2/2)$ when the factors are positive and $\omega<1$. The hull contains the disk of this radius, giving another choice of $H$ in A2. This is especially helpful when the two denominators differ by one.

## 2. A side determines how much the two turns can differ

This is a way to strengthen the chord comparison without classifying any permutations. In B2 every good draw uses one of two lifts $+\pi,-\pi$. Near the middle of a polygon side the two signs must have nearly equal mass when the radii are nearly equal. The estimate below quantifies this even with leakage.

Use the B1 normalization on the first $h$ positions, so $\|v\|=1$, $\min|v_i|=\rho$, $Z=\langle |v|^{-2}\rangle$, $s=\pi/h$, $c=\cos s$. Suppose $h\ge28$, $h\rho^2\ge R$, $Z\le Z_*$. Choose the nearest side normal in angle. A violation implies $\Re\lambda'>c$, and $|\Im\lambda'|\le s(1-2\nu)$ where $\nu$ lower bounds $\operatorname{dist}(h\alpha,\mathbb Z)$. As in B2 let $X$ be the rotated arrival vector. Good draws preserve the prefix, have all relative angles of modulus at most $1.28$, and have total $\pm\pi$. Write $\zeta=e^{\pm is}$, $W=X/\zeta$ on these draws. Put $b=\mathbb E(\zeta\mid\text{good})$, $q=\Pr(\text{good})$. If $q=0$ use the B2 convention $b=c$. At a proper cut suppose the normalized squared radius gap is at least $K_0/h$.

### Balance lemma

Let $0<\xi<1$ be a desired bound for $|\Im b|/\sin s$. Set
$$
A=c-\pi/R,\qquad P=\pi/(2R),\qquad B=1.40R/\pi^2.
$$
Assume $1<B\le60/\pi^2$, $Z_*\le1.165$. Take $T>0$ satisfying
$$
T(1-1/B)\ge\sqrt{Z_*/B}+\xi/B,\qquad
T(K_0/\pi^2-1)\ge \xi+Z_*/(4T).
$$
Omit the second test at full rank. If
$$
AT>P,\qquad 1-2\nu+\frac{(Z_*-1)T^2}{AT-P}<\xi\,\operatorname{sinc}s,   \tag{3}
$$
then $|\Im b|\le\xi\sin s$.

**Proof.** Write $D=\int_{\rm good}\|W-v\|^2/s^2$ and $\delta=Z_*-1$. Split the bad draws into preserving and leaking parts, indexed by $i=0,1$. Use their unconditional probabilities $p_i$ and $Y_i=\int_i\|X-v\|^2/s^2$. The preserving bad estimate in B3 gives $Y_0\ge Bp_0$. Indeed a large angle costs at least $4R\sin^2(.64)>1.40R$ after multiplying the unscaled squared norm by $h^2$, and the absolute total of at least $3\pi$ otherwise costs more than $60$. A leak contributes at least $K_0/h^2$ in missing squared norm.

On a good draw $\langle\log(W/v)\rangle=0$ with the indicated lifts. Apply B4 first with angle zero, then with $\arg\zeta$. The endpoint angles have modulus at most $1.28+s<\pi/2$. This gives
$$
|\Im\langle\bar v(W-v)\rangle|
\le\sqrt\delta\,\|W-v\|+\frac{\|W-v\|^2}{2\rho^2},
\qquad
|\Im\langle X/v\rangle-\Im\zeta|\le\frac{\|W-v\|^2}{2\rho^2}.
$$
The first bound uses $\|v-v/|v|^2\|\le\sqrt\delta$. Since $\Re\langle\bar v(W-v)\rangle=-\|W-v\|^2/2$, the first inequality bounds twice the good support excess over $c$ after division by $s^2$. Add the bad excess as in B3, using $2(1-c)\le s^2$, $\sin s\le s$ and Cauchy. Strict exteriority gives
$$
(Y_0-p_0)+Y_1+(K_0/\pi^2-1)p_1<2\sqrt{\delta D}-AD.             \tag{4}
$$
At full rank all terms indexed by 1 vanish.

Now $\mathbb E\langle X/v\rangle=\lambda'$ exactly. The second logarithm bound and Cauchy on each bad class imply
$$
q|\Im b|/s \le 1-2\nu+PD+\sum_i\sqrt{Z_*p_iY_i}.
$$
Add $(1-q)\xi\operatorname{sinc}s$ to both sides. On the right each new term is at most $\xi p_i$. Together with its square root this costs at most $T$ times the corresponding charge on the left of (4), by the two conditions on $T$ and Young's inequality on the leaks. Complete the square in $\sqrt D$ to obtain
$$
q|\Im b|/s+(1-q)\xi\operatorname{sinc}s
\le 1-2\nu+\delta T^2/(AT-P).
$$
This proves the lemma.

### Use in the comparison

The multiplier of the logarithm remainder in B3 is proportional to $|\Im b|$. Thus replace the upper estimate $\pi/(R c^2)$ for $t$ there by $\xi\pi/(R c^2)$ and multiply the mixed term in (5) there by $\xi$. The variance bound for $\zeta$ still uses $s^2$. All other B2–B3 estimates remain available. In particular retain the old mixed-term bound on leakers if convenient. The checker uses $K_0=14.5$, increases the ordinary $K$ to at least $K_0$ when using this lemma, and skips the alternative gap bound with threshold 8 in this branch. At full rank no gap is assumed.

A useful feature of (3) is that it uses only the angle, an inverse moment and a minimum radius. The Fourier estimate does not enter its proof. When these data fail (3) the original worst-case bound $|\Im b|\le\sin s$ still works.

## 3. Checking the constants for small ranks

Here are the changes to B2–B5. They exploit the fact that the exceptional cycle omits an **integer** number of positions and that omitted positions have already spent part of the allowed energy. No Fourier coefficients or permutations are enumerated.

### Leakage and the bad draws

Keep the notation $x,\Gamma,\ell,L,z,F$ of B1–B3, in particular $z$ here is a bound for $|1-\lambda^2|/x$. Write $w=z(z-1.2)$. At full rank take $f=3.6/w$ since $\Gamma=\ell=0$ and $m=\langle v\rangle=0$. At a proper cut with normalized squared gap at least $\kappa/h$ take
$$
f=3.6(.5+Vh/(2\kappa))/w,\qquad F=f/(1-f).
$$
Indeed, for $t=\Gamma/x$ and $a=2Vh/\kappa\ge2$,
$$
(x-\Gamma)(x-\Gamma+2V\ell)/x^2
\le (1-t)(1+(a-1)t)\le a^2/(4(a-1))\le .5+a/4 .
$$
Use $\kappa=10$ in the ordinary comparison, 8 in the optional sharper one. The ordinary threshold is
$$
K=10+22(Z-1)+6.9L^2+(3+.56h)F,
$$
with the additional lower bound from §2 when applicable.

The original two tables are retained verbatim. Each extra row is either restricted to full rank, or works for both kinds of cuts. Within a row the indicated ceiling on $V$ is sufficient for checking the coefficients of B3. For $f$ the kernel always uses the global upper bound on $V$ from the floors. Write $k$ for the absorption coefficient of B3.

* Ordinary rows with $R\ge17$ retain $k/c<.20$, $F\le.1$, $kC_T<.90$.
* Ordinary extra rows with $R<17$ require $k/c<.24$, $2(k/c)V<.56$, $kC_T<.90$. Require $w\ge16\cdot3.6(.5+Vh/16)$ so even the sharper comparison uses $F\le1/15$.
* Rows restricted to full rank may use $k/c<.27$, $kC_T<.955$, $w\ge26\cdot3.6$ and $F\le1/25$. No leakage term is present.

Thus $(1+F)kC_T<1$ and $kF<1/2$. In (5) of B3 the coefficients of $Y$ and $p s^2$ before applying Young are bounded by $3(k/c)F\le.06$ and $1.5(k/c)F\le.036$. For the terms involving leakage use $1.5(k/c)F\le.36F$ and $\pi^2(1+.36F)<10+3F$. As before the coefficient of $hF\Gamma/\kappa$ is at most $.56$.

We may choose the Young parameter separately on different bad draws. Before Cauchy, projection of the row equation gives $q\|w_\perp\|\le\int_{\rm bad}\|X-v\|$. On the leaking part of the ordinary test use $.48$. In the sharper test use the $u$ of B3 and replace $.3F$ in $P_*$ by $.36F$. On preserving bad draws the old rows keep the original B3 estimate. For the new rows choose the good angle threshold $\theta=1.30$ for $h\ge32$, $1.27$ for $25\le h<32$ and $1.20$ below 25, overridden by $1.28$ in §2. The guard checks $\theta+s<1.5$, $2\theta+2s<2.8$, the $3\pi$ lower bound and
$$
(.94-u)4\sin^2(\theta/2)R>1.036\pi^2+10.3\,\xi^2(Z_*-1)/u
$$
for some $u\in\{.15,.20,.30\}$, using $\xi=1$ outside §2. Thus each preserving bad draw pays its share regardless of the choice on leakers.

### Pair estimate at an individual rank

For the additional rows in B5 use $s_*=s=\pi/h$, $s_1=\pi/R$ and the averaged error $A(X)$ from the second table of B5. With $X=\min(.79/s_1,4/Z_*)$ use the double-turn trial slope $Xs$. This gives
$$
p_2=\frac{X(8-X(Z_*+A(X)))}{4\operatorname{sinc}^2s},\qquad
C_{\rm far}=2\cos(2s)+[2+2\cos(2s)-p_2]_+/y .
$$
The second formula follows directly from $T+T_+=2\cos(2s)E'+2a$ when $D'\ge ay$. Keep the single-turn and long-cycle tests of B5. Use $y$ in $.020,.021,\ldots,.169$, checking the slope and omitted-fraction bounds for the chosen value.

For each integer $j\ge0$ with $t=j/h<t_0$ set $Q=1-t$ and $\epsilon=(s/Q)^2$. Take $\eta=.075$ and $d_*=1+1/\eta$ as before. In a row restricted to full rank set both to zero since $m=0$. In (8) of B5 the third charge divided by $a$ is at least
$$
d=\frac{t(2-t-V_*-(1+\eta)V_*t/Q-\epsilon)}{Q^2+\epsilon t}.
$$
Check positivity of the bracket, $40>d_*/Q^3$ and $4(1-\epsilon)\ge3.7$ for the primed multiplier bound. Discard $d\ge y$ since $r=D'/a<y$ here. The other three charges together cost at most $r-d$. Put
$$
H=V_*(1+(1+\eta)t/Q),\quad C_a=\frac{d_*}{Q(40-d_*/Q^3)},\quad C_e=\max(C_a,1/2.7).
$$
The mass outside the two first modes is at most $Ht+C_e(r-d)$ by the off-cycle bound, the constant-mode estimate and the primed spectral gap. In the signed area estimate the off-cycle and primed errors together are at most $(y-d)/1.4$, since their coefficients $t$ and $1/1.4$ multiply disjoint charges. Hence use
$$
m_0=\tfrac12\left[1-Ht-C_e(y-d)+Q\left((p_2-2-y)/2-(y-d)/1.4\right)\right].
$$
Check the inner area bound is positive and $m_0>0$. With $S=1-s^2/6$, $C_m=(1+1/Q)^2/(4S^2m_0)<3$, the final estimates of B5 give
$$
T/a-3|M|^2\le
\left(H+\frac{t}{(Q S)^2}\right)t
+\max\left(3.2,(1+\pi t/2)^2,C_a\right)(r-d)
+\frac{3C_m}{3-C_m}(Ht+C_e(r-d))^2.
$$
Compare this to $C_T r$ at $r=d,y$ only. The difference is convex and is zero at $r=d=0$. Together with $C_{\rm far}$ this proves (7) of B5. All these estimates are uniform over the indicated radius ranges.

The guard uses rational upper bounds on $s,s_1$ and $t_0$ and a lower bound $l$ on $s$ for the upper estimates $1-l^2/6+l^4/120$ on sinc and $1-2l^2+2l^4/3$ on $\cos(2s)$. Trials may round $X$ down using the upper $s_1$. For the balance test it uses a rational upper square root in the choice of $T$, increasing $T$ if necessary for the leakage condition. This selects a particular admissible $T$ at the row ceilings, valid throughout the row.

## 4. Use the angle of a support line

The variance estimate in A2 admits a short improvement that is useful close to the minimum number of vertices. Let $\tau$ be a derivative bound there and $\eta=\arctan\tau$. On a whole edge with half-angle $b_i$ the log radial increment is at least
$$
\log\cos\eta-\log\cos(2b_i-\eta)
\ \ge\ 2(\tau/\eta)b_i(b_i-\eta).
$$
For the second inequality take the tangent of $x\mapsto-\log\cos\sqrt{x}$ at $x=\eta^2$. Its derivative is increasing because $\tan t/t$ is increasing on $0<t<\pi/2$. The edge endpoints lie in the open supporting half-plane. Summing proves $\sum b_i^2\le\pi\eta$. The same bound persists after subdivision. This replaces $\tau$ by $\eta$ in the variance in A5.

For the second radius floor of A2 apply the forward version with $\eta_0=\arctan\tau_0$. The Cauchy bound there on $2\sum b_i(\eta_0-b_i)_+$ is $\eta_0\sqrt{\pi(k\eta_0-\pi)}$. The tangent introduces the factor $\tau_0/\eta_0$. Thus the whole-edge loss is at most
$$
\tau_0\sqrt{\pi(k\eta_0-\pi)}.
$$
Keep $\tau_0$ in the partial-edge terms. Use $\eta\le \tau-\tau^3(1/3-\tau^2/5)$ for $\tau<.5$ and $\eta\le\tau$ otherwise.

Two more elementary refinements are useful. The exact deficit at fractional position $u$ on a side of $\Pi_m$ is
$$
\frac{2\sin(\pi u/m)\sin(\pi(1-u)/m)}{\cos(\pi(1-2u)/m)}.
$$
In the bounds $f,g$ of A1 one may keep both sinc factors in the numerator and bound the denominator at the largest $|1-2u|$ in a panel. Use the degree-four upper bound for sinc at lower arguments and $1-x^2/2$ for cosine at an upper argument. The checker uses this refinement for $N\ge28$. Also for $jE<1$,
$$
r^{-j}-1\le \frac{jE}{1-(j+1)E/2}.
$$
Indeed consecutive coefficients of the negative binomial series after the linear term have ratio at most $(j+1)/2$. Use this for both returns in A2, cancelling the factor $t$ in the forward estimate as before.

## 5. Replaying the proof

In A1 fix $(d,e,\lfloor n/d\rfloor)$ throughout one interval of orders. Pad to its upper endpoint $N=\min(39,d+e-1,(\lfloor n/d\rfloor+1)d-1)$ as in A1. The proof uses each new polygon $\Pi_h$ only after certifying a positive floor at its rank. Hence the same exclusion covers every original order in the interval. This also explains why one failed group is charged to *all* its orders. A panel reaching one of the arithmetic or depth limits is unresolved.

Start with A2 and §1. Skip invalid bounds, in particular $dE\ge1$ or $(e-d)E\ge1$, and use the reverse bound only for $d\ge8$ with upper angle below 1. Require $H\ge.7$ and initial rank at least 4 for $N<32$, at least 12 for $N\ge32$, unless the vertex count already contradicts $N$. Use the A6 procedure with 256 bins. Restrict the A5 stopping trials to $s<1.4$ so the cosine lower bound is positive. Repeat the same conditional test in A4 for at most 24 passes, retaining the stronger floors under the same hypothesis and stopping when the floors no longer change. The validity of each pass follows by induction. No fixed-point convergence is assumed.

At dyadic denominator at least 256 one can split the number of hull vertices as in A2. At $d\le10$ the alternative with §2 can be tried at a terminal cut and at full rank. Trying the ordinary argument first avoids losing an exclusion if a weaker cap stops a later search early.

From denominator 512 one may split a reference gap at rank $k=M$ or $e$ between the initial rank and $N-1$. Use endpoints $0$, upward roundings of $i/(8k)$ for $1\le i\le63$, and $1$. A verified span covers $(l,u]$, including zero when $l=0$. Impose the upper cap at $k$ and use the lower hypothesis in §1. A proved cap at most $l>0$ rules out the span. The program advances only across verified spans. Failed trials have no monotonicity implication.

There is one useful alternative when $N<2d$ and $d,e$ are both available as proper reference cuts. For a threshold $b$ cover $g_d>b$ using $k=d$, then cover the whole range of $g_e$ under the extra cap $g_d\le b$ using $k=e$. Both calls must pass at the same $b$. The checker tries $.14,.10,.07$. This is a union of two one-dimensional searches. It avoids subdividing a rectangle of two unknown gaps.

The angle parameter $t$ is bisected, starting at $[0,1]$. The maximum dyadic denominators are $256$ below $N=30$, $1024$ for $30,31$, and $16384$ above. The limits bound effort. Sharper tests can be added without changing a previous exclusion.

The source uses the A6 fixed-point convention. In the extra table the five columns are minimum rank, full-only flag, $1000V_*,1000Z_*,R$. In the balance tables the columns are full-only flag, $1000V_*,1000Z_*,R,1000\xi,1000\nu_{\min}$. The first balance table applies from rank 28 through 39. The second applies only at full rank 32. The rational guard checks every rank in each row, and checks that the two inherited tables match their source. It checks 103 additional rows, 1,022 rank comparisons, with largest upper rounding of $kC_T$ at most $.954995211$. The two old tables have their own guard.

### Two optional refinements below 32

The theorem from 32 needs neither of these. The driver reproduces the precise small source changes used in the supplemental runs, checks the resulting SHA-256 values before compiling, and merges only whole-sector successes.

1. At rank 16 use one additional ordinary row $V_*=1.16$, $Z_*=1.032$, $R=14.35$ with the $R<17$ leakage guard. The rational test uses $y=.096$ and gives $kC_T<.899$. This is tested for $(N,d,e)=(30,15,16)$ and $(31,16,e)$ for every odd $e$ from 17 through 31.
2. In §3 at proper cuts of rank at least 16, take the intermediate expression $a^2/[4(a-1)]$ instead of $.5+a/4$ at $\kappa=10$. It increases for $a\ge2$ so rounding $a$ up suffices. This is tested for $d=2$, $e=N=27,29,31$.

### Check record

| Check | Groups | Unresolved in this check | Visited successful panels | Fine panels |
|---|---:|---:|---:|---:|
| Common kernel | 696 | 267 | 10,670 | 8,884 |
| Rank 16 | 9 | 1 | 275 | 242 |
| Leakage | 3 | 2 | 146 | 136 |

Panel counts include successful portions visited before a group stopped. The first refinement supplies seven additional groups since one of its successes was already covered. The second supplies one. The 40 base shards and 9 and 3 supplemental shards were checked for distinct complete indices, input digests, group counts, incidence counts and agreement with the independently enumerated orders. These checks and the rational comparisons support reproducibility. Independent mathematical review remains pending.

An earlier attempt to extend the code below 32 tripped the nonnegative-division assertion because $1-s^2/2$ could be nonpositive for a stopping trial at small rank. That attempt supplied no coverage. The explicit $s<1.4$ condition in this version keeps only valid trials.
