# A second polygon records every homogeneous convex test on the marks

Here is a planar consequence of uniform column mass, independent of the case ledger. For a centered noncollinear list of marks z_i, group the nonzero marks by ray. Write γ_j for those distinct directions in circular order and b_j for the sum of the moduli on ray j. Then Σ b_j exp(iγ_j)=0. Construct a polygon P by concatenating, in this order, the edge vectors i b_j exp(iγ_j). It closes and is convex. Its outward normals are exp(iγ_j), its side lengths are b_j, and it is unique up to translation.

**Proposition.** The inequalities Σ f(λz_i)≤Σ f(z_i) for every finite convex positively homogeneous f on the plane are equivalent to the existence of a translate of λP inside P. For nonreal λ this is equivalent to translating P so that λP⊆P about the origin. Every doubly stochastic eigenmarking meets these conditions by Jensen and its column sums.

Here the usual hull uses the marks as points, while P uses their lengths as boundary masses. In particular P remembers the total length on a repeated ray. This test can use a two-variable linear program even for a marking with many coordinates.

**Proof.** Let h be the support function of P sampled at its edge normals. Between consecutive edge normals the supporting vertex is fixed, so the support function equals the sine interpolant of h. Its derivative jump at γ_j is the side length b_j. Thus Lh=b in the [notation of the curvature identity](POLAR-CURVATURE-LEAKAGE.md). The samples t of a convex homogeneous function have Lt≥0: their sine interpolant is the support function of the polygon cut out by the sampled supporting half-planes, possibly with redundant sides. Conversely Lt≥0 suffices for the homogeneous interpolant to be convex, by its nonnegative derivative jumps. Linear terms cause no difficulty since the marks are centered.

Put r=|λ| and θ=arg λ. For the interpolated functions the stated comparison becomes

    0 ≤ tᵀ(b−r M_θᵀ b) = (Lt)ᵀ(h−r M_(−θ)h).

The second identity follows by rotating the interpolation and moving the symmetric curvature matrix to the other factor. Since ker L is spanned by the sampled cosine and sine, the vectors Lt≥0 range over exactly the nonnegative vectors orthogonal to both. The elementary linear alternative therefore gives a planar vector v with h_j−r h_P(γ_j−θ)≥<v,exp(iγ_j)> at every original edge normal. These are precisely the facet inequalities for v+λP⊆P. Conversely they imply the comparison for all the interpolants. The value of an arbitrary convex homogeneous function between consecutive sample rays is at most its interpolated value there, while source values coincide at the sample rays, so the comparison also holds for that function. Translating by the fixed point of x↦v+λx gives the origin-centered inclusion.

**Two checkable consequences.**

1. Feasibility in v involves only the original edge normals. If it fails, some pair or triple of these planar half-planes already fails, by Helly's theorem. This certifies failure of a homogeneous convex test without searching assignments.
2. For every integer j≥2, put B_j=Σ |z_i| exp(ij arg z_i) (omit zeros) and L=Σ |z_i|. Then

       |1−r exp(ijθ)| |B_j| ≤ (j²−1)(1−r)L.

   A direct proof uses f(z)=|z|[1+cos(j arg z−φ)/(j²−1)]. This is convex because its angular curvature f''+f on the unit circle equals 1−cos(j arg z−φ)≥0. Apply Jensen and optimize φ. The inequality includes repeated rays and interior marks and does not depend on n.

The two polygons alone need not realize a prescribed marking. For example take three points on each coordinate half-axis. On each real half-axis use radii 1, 1/2, 1/2. On each imaginary half-axis use 1, 3/4, 1/4. Both polygons are squares admitting rotation by i. No doubly stochastic matrix on this marking has λ=i: equality in the summed squared-norm Jensen inequality would force every positive arrival at row k to equal iz_k. Uniform columns would then require the original multiset of marks to be rotation-invariant, which it is not. This example concerns a fixed marking; i itself has ordinary permutation witnesses.
