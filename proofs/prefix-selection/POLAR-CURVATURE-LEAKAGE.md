# How proximity to a stochastic polygon boundary limits mass transport

Private project proof for review, 15 December 2026. A polygon with k vertices gives a stochastic realization of order k. Here the *slack* in that comparison controls how much mass the original doubly stochastic matrix can send from vertex rows into its interior. In particular, sharpness gives an exact smaller doubly stochastic witness if the nonvertex marks are strictly interior and each vertex occurs once.

## Two interpolants on the same rays

Let the distinct vertices of the eigenvector hull be b_i exp(iγ_i), in cyclic order, with largest radius one. Write K for this polygon, λ=r exp(iθ) for its nonreal eigenvalue and R_j for the outer stochastic radius at θ in order j. The origin lies inside K. Put w_i=γ_{i+1}−γ_i in (0,π), u_i=1/b_i. For γ_j≤β≤γ_{j+1}, the linear coordinates of the unit vector exp(iβ) in the two endpoint unit vectors are

    ψ_j(β)=sin(γ_{j+1}−β)/sin w_j,   ψ_{j+1}(β)=sin(β−γ_j)/sin w_j.

All other coefficients vanish. Thus f_u(β)=Σ ψ_j(β)u_j is the radial gauge p_K(exp(iβ)). Set M_θ(i,j)=ψ_j(γ_i+θ). For any θ, M_θ is nonnegative, has eigenvalue exp(iθ) on the sampled first harmonics, and r M_θ u≤u by invariance. Write s for its spectral radius, so s≤1/r.

Define a real symmetric cyclic matrix by L_ii=−cot w_{i−1}−cot w_i, L_{i,i−1}=csc w_{i−1}, L_{i,i+1}=csc w_i. The distribution f_u''+f_u has mass (Lu)_i at γ_i, the jump of its derivative there. Testing against the rotated hats, or integrating by parts twice on their common refinement, gives

    L M_θ = M_{−θ}ᵀ L.

Indeed its (i,j) entry on the left integrates ψ_j(·+θ) against ψ_i''+ψ_i. Moving the derivatives onto the rotated hat gives the right-hand entry. The kernel of L consists of the two first harmonics: a function with no derivative jumps solves f''+f=0 globally. The quotient map induced by L conjugates M_θ modulo those harmonics to the restriction of M_{−θ}ᵀ to their annihilator. On the first harmonics each rotation has characteristic polynomial X²−2 cos(θ)X+1. Consequently the two interpolation matrices have identical characteristic polynomials.

Suppose r>R_{k−1}. In Frobenius block form, some diagonal irreducible block of M_θ carries exp(iθ). If that block were proper, rescaling it by its positive right Perron vector and dividing by its Perron root s_B would give a row-stochastic matrix with eigenvalue exp(iθ)/s_B. Its radius is at least 1/s≥r, contradicting the lower-order bound. Thus M_θ is irreducible. The same proof applies to M_{−θ} by reflection and the characteristic polynomial identity. The full rescaling shows r≤r_*:=1/s≤R_k.

Choose a positive right Perron vector t for M_{−θ}, normalized by min t_i=1. Its interpolant is a convex homogeneous gauge. To see this, sample any positive convex gauge on the rotated rays and interpolate. The new unit ball is the polygon inscribed in the old, rotated ball along the prescribed rays. It is convex (a sampled point on a flat side may be redundant). Thus M_{−θ} preserves the closed cone of convex sampled gauges, as does addition. Apply normalized powers of I+M_{−θ} to the constant samples 1, whose interpolant is the gauge of a polygon inscribed in the unit circle. Irreducibility and the positive diagonal give convergence to the Perron ray. Its unit ball K_* is invariant under r_* exp(−iθ), by interpolation at the generating vertices and convexity.

Now c=Lt is nonnegative by convexity. It is nonzero since a positive periodic function cannot be a first harmonic. Duality gives M_θᵀ c=s c, so every c_i is strictly positive. This produces the **left Perron weights from ordinary polygon curvature**. If the disk of radius H lies in K_* then Σc_i=∫f_t≤2π/H. In what follows take H>0 valid for both K and K_* after unit circumradius normalization. The project uses an angle-and-radius bound valid for every such invariant polygon, monotone with increasing radius and invariant under reflection. A separate H_v≤min b_i may use a stronger bound specific to the vertices of K.

## Quantitative transport

Let each original vertex have one representative row i. Convexity of the gauge and the row eigen-equation give

    r (M_θu)_i/u_i = p_K(λ b_i exp(iγ_i)) ≤ Σ_j A_ij p_K(z_j).

Multiply the resulting deficit inequality by c_i u_i and sum. Its right side is (1−rs)cᵀu ≤ (1−r/R_k)2π/(H H_v). If δ≤min c_i is positive then, since u_i≥1,

    Σ_{i vertex reps, j} A_ij (1−p_K(z_j)) ≤ 2π(1−r/R_k)/(H H_v δ).       (1)

At equality r=R_k every positive transition out of a vertex row goes to a boundary mark. With one mark per vertex and all others strictly interior the k representative rows are closed. Their k column sums are each at most one and sum to k, hence all equal one. This block is a doubly stochastic witness for the *same* λ.

For general r let ξ_i be the exterior turning angle at vertex i of K_*. If the two adjacent outward normals make signed angles a≤b with the vertex ray, then −π/2<a≤b<π/2 and c_i=t_i(tan b−tan a)≥b−a=ξ_i. The ξ_i are successive angular gaps in the polar polygon. A2 of the common proof and §4 of SMALL-ORDERS apply to that polygon by transposed rotation invariance. For any available angular return bound η=arctan τ (or a rigorous upper bound),

    Σ(ξ_i/2)² ≤ πη,     Σξ_i/2=π,
    δ = 2π/k − 2 sqrt((k−1)/k · (πη−π²/k)) ≤ min_i c_i.                 (2)

The second inequality uses Cauchy on the other k−1 centered gaps. If πη<π²/k the polygon is already impossible. Positivity of δ implies η<π/(k−1). The same variance inequality would rule out every invariant polygon on k−1 or fewer vertices at radius r or higher. Thus in this application (2) also supplies the required irreducibility hypothesis: a lower-order stochastic witness at that radius would yield exactly such an invariant polygon.

Order the original radii a_1≥⋯≥a_n. Let p be the probability that a permutation in a Birkhoff decomposition breaks the top-k set, C its expected number of departures and D its expected sum of departing radii minus entering radii. Then C≥p. Put B=2π(1−r/R_k)/(H_v δ). If the k vertices occupy those first k positions, p_K(z_j)≤a_j/H and (1) give

    (H−a_{k+1}) C ≤ B,     D ≤ (1−H) C + B.

In the second estimate, each individual lost radius is at most one. For each crossing arrival, 1−a_j ≤ (1−H)+H(1−p_K(z_j)); sum over the crossing entries. Consequently a_{k+1}≥H−B/p for p>0. If a vertex lies below rank k the same radius bound holds directly because a_{k+1}≥H_v when H_v≥H (take H_v at least H). Under the additional cut hypothesis a_k−a_{k+1}>l>1−H all vertices must lie in the prefix, and D≥l C implies D≤B l/(l−1+H). These inequalities can be inserted into the existing cut induction using its certified lower bounds for p. They require no assumption on interior radii beyond that explicit cut hypothesis.

## Computing the stochastic slack

Use the [polar stochastic-boundary equation](STOCHASTIC-VERTEX-COUNT.md) with its q,s,m,u,v notation. A lower bound x for 1−R_k follows whenever

    sin v(1−cos u)+sin u(1−cos v)
      > [1−(1−x)^q] sin v + [1−(1−x)^(s/m)] sin u.

For a≥1 the factor 1−(1−x)^a is at most ax−a(a−1)x² max(0,1−ceil(a)x)/2, by the integral Taylor remainder and Bernoulli's inequality. For 1≤a<2 the second derivative in the remainder only grows in magnitude. Bounds on sine and versine use alternating Taylor terms at angles in [0,1]. Any individual accepted lower bound x is valid even if the search for it is stopped early. If 1−r≤E and x≤E use (E−x)/(1−x) for 1−r/R_k. When x>E the panel is already excluded.

The existing project certifies PM by other means in these orders. The present contribution concerns replacing order-specific arguments with a common polygon comparison. The sharper finite replay currently works in concert with radius and angular estimates; the curvature theorem itself is independent of those implementations.
