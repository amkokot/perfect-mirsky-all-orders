# Removing every line constraint in the four-state theorem

Research proof for independent review. This strengthens the [five-cluster result](FOUR-STATES-FROM-FIVE-CLUSTERS.md). All coordinates can move independently in the plane. The proof uses the same cyclic planes and two ideas about their slack. On the sides incident at 1, interpolate the two active planes and use the omitted rows to correct the resulting angular error. On the other sides, the strict mixed estimate absorbs perturbation directly.

## Result

Let $1\le k\le r$. Start with $r$ copies of each of the four marks
$$
     x_0=-8-8i,\quad x_1=12-8i,\quad x_2=12-3i,\quad x_3=-38+22i,
$$
and any $k$ further marks of mean $t=22-3i$ in the closed disk of radius $3/2$ about $t$. Move **every mark independently** by any complex increment of modulus at most
$$
                        \epsilon=10^{-5} k/r .
$$
Center by subtracting the new mean, and call the resulting vector $z$. If a doubly stochastic matrix satisfies $Az=\lambda z$, then $|\Re\lambda|+|\Im\lambda|\le1$. Thus every eigenvalue obtained this way has a four-state cyclic realization. The vectors include a relatively open set of centered configurations at each allowed order, with all coordinates distinct if desired. For every $n\ge17$ one can take $r=\lceil n/5\rceil$, $k=n-4r$. At $r=4$ we have $k/r\ge1/4$. For $r\ge5$, $k\ge r-4$ gives $k/r\ge1/5$, so $2\cdot10^{-6}$ is a common disk radius. The allowed set includes dimension five as well. Translation back to centered vectors and arbitrary nonzero common complex scaling preserve the conclusion.

## The row test

Write $N_l=(1+i)i^l$, $D_l(\lambda)=\Re(\bar N_l\lambda)$. Given row vectors $a_i\in\mathbb C$, arrange
$$
               \sum_i\bar a_i z_i=M\bar N_l,\qquad M>0.                \tag{1}
$$
If the identity assignment maximizes $\sum_i a_i\cdot z_{P(i)}$, then $D_l(\lambda)\le D_l(1)$ by Birkhoff and the eigen-equation. Only $l=0,3$ have $D_l(1)=1$. On those sides we will make the identity optimal with strict slack between different groups. Since all rows in a group have the same test vector, within-group permutations are harmless. Adding a common translation to the target marks does not affect assignment optimality.

Use the weights, plane intercepts, prices and table from [the preceding proof](FOUR-STATES-FROM-FIVE-CLUSTERS.md). Let $v$ be the original uncentered vector, $z^0$ its centering, $H$ the four retained groups, $T$ the remainder. Thus $|z_i-z_i^0|\le2\epsilon$, $U^0=\sum_{i\in T}z_i^0=kut$ with $u=5r/(4r+k)\ge1$, and $|U|=|\sum_{i\in T}z_i|>21k$. At the original vector the row coefficients
$$
      a_i^0=s_{j+l}=N_l C i^j\quad(i\in H_j),\qquad
      a_i^0=b=\beta_l N_l t\quad(i\in T)
$$
give (1) with $M=r|C|^2+493ku\beta_l$, by summing the Fourier coefficient and the omitted group. Here $C=-50-55i$, $|C|^2=5525$.

## Incident sides

Fix $l=0$ or $3$, let $l'=3-l$ and $\rho=10^{-3} k/r$. On group $H_j$ use the slope and intercept
$$
    a_j=(1-\rho)s_{j+l}+\rho s_{j+l'},\qquad
    d_j=(1-\rho)h_{j+l}+\rho h_{j+l'}.
$$
Write $a_i=a_j$ on this group. Keep $M$ fixed and choose the common tail vector $b'$ by $\bar b'=(M\bar N_l-\sum_{i\in H}\bar a_i z_i)/U$. This achieves (1). At $z^0$ the change of the head sum is $2\rho r |C|^2=11.05k$ in modulus. The further change using $z$ with these head slopes and the old $b$ costs at most $2\epsilon(424r+3200k)$. Consequently $|b'-b|<.54$.

At $x_j$ the plane $a_j\cdot v-d_j$ equals $w_j$. Every other interpolated head plane is below it by at least $200\rho$, since at least one of its two original planes is inactive and the least positive old slack was 200. A perturbation by $\epsilon$ changes any such difference by at most $212\epsilon<200\rho$. The new group plane therefore wins uniquely among the four head planes on each of its intended targets.

It remains to put a fifth plane of slope $b'$ above these four on $T$ and below them on $H$. Before perturbation the least omitted value of $b\cdot v-p(v)$ exceeds its largest retained value by at least 400, by the side 0 and 3 rows of the earlier table (even allowing its original head errors). At the original retained centers the maximum of the interpolated head planes equals $p$. At every omitted point that maximum is at most $p$, since interpolation is convex. Hence the same separation holds with this new maximum in place of $p$. Replacing $b$ by $b'$ and perturbing the marks changes the difference between the two extrema by at most $2(45\cdot.54+3307\epsilon)<50$, as $|v_i|<45$. Take the fifth intercept between the two extrema. Each row's intended group now maximizes its own plane at its assigned target. Summing these inequalities bounds every reassignment by the identity score, because each group retains its row count. This proves both incident sides.

## Opposite sides

For $l=1,2$ work at $z^0$ with the original slopes. For every doubly stochastic $A$, put $\alpha_i=\sum_{a\in T}A_{ai}$. The first two columns of the earlier slack calculation and the bounds on the omitted scores give, for **every** $i$,
$$
         b\cdot z_i^0-p(v_i) \le 493u\beta_l-1175-30.
$$
Indeed in uncentered coordinates the upper bound is $493(2u-1)\beta_l-1175-30$; centering changes this upper bound by $493(1-u)\beta_l$. On the retained groups the smaller unperturbed margin is $600/11$, and on $T$ the margin is at least $986\beta_l$ minus the last column of the table. Summing the four supporting plane inequalities on the retained rows, then adding the omitted rows, yields
$$
     \sum_i a_i^0\cdot(Az^0)_i
       \le r|C|^2+1175k+\sum_i\alpha_i(b\cdot z_i^0-p(v_i))
       \le M-30k.
$$
This is an assignment inequality and uses no eigen-equation at $z^0$. The centered perturbation changes the left side by at most $2\epsilon(424r+3200k)$. When $Az=\lambda z$, the resulting sum differs from $M D_l(\lambda)$ by at most the same quantity since $|\lambda|\le1$. As $4\epsilon(424r+3200k)<30k$, both remaining sides follow.

## General form of the perturbation argument

The proof only needs a fixed finite collection of groups and a nonzero omitted sum. On a side through 1, suppose two active head planes per group have a strict gap to any third plane, the omitted scores are strictly separated from all retained scores, and the original test has the desired complex coefficient. Mix in an arbitrarily small positive amount of the other active plane. The old ties across groups become strict. Correct the aggregate coefficient by changing the common omitted slope, a continuous operation when $U\ne0$. For a sufficiently small mixing amount the omitted separation persists. These strict intergroup comparisons then persist on a neighborhood after recalculating the omitted slope. On each other side a strict upper bound for the assignment score persists by continuity. Finitely many such tests give an open neighborhood of configurations with a common polygon replacement. This explains why the repeated-label calibration produces an open set even though its original contact equalities are unstable.
