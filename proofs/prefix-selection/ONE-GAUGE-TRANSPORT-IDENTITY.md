# The same cut identity in a circle and in a stochastic extremal polygon

Let z be a nonreal eigenvector marking for a doubly stochastic A, with eigenvalue λ=r exp(iθ). Start with any convex positive homogeneous gauge f positive off zero. Put y_i=f(z_i), u_i=z_i/y_i when y_i>0. Choose a supporting linear form l_i for the gauge at λz_i. For a zero target take the zero linear form; terms y_j l_i(u_j) are interpreted as zero at zero marks. Then for **every** subset S,

    R_S(y) + Σ_{i∈S,j} A_ij y_j [1−l_i(u_j)] = Σ_{i∈S} [y_i−f(λz_i)],
    R_S(y) = Σ_{i∈S} y_i − Σ_{i∈S,j} A_ij y_j.                         (1)

This follows by applying l_i to the row eigen-equation. The bracket costs are nonnegative. When S is an upper level set of y with adjacent gap g, uniform column sums give R_S(y)≥g C_S, where C_S is the expected number of crossings in one direction in a Birkhoff draw. The same proof works directly with the crossing entries of A.

* For the Euclidean gauge, y_i is the usual radius; the price is 1−cos(γ_j−γ_i−θ) on nonzero rows and the total budget is (1−r)Σ_S y_i. This is the radial and angular bookkeeping of [the common cut proof](PM-FROM-40.md).
* Interpolate on **all distinct nonzero mark rays** and take the convex positive Perron gauge f from [the circular contact theorem](CONTACT-ON-THE-STOCHASTIC-BOUNDARY.md). Its gain on those rays is s, so f(λz_i)=q y_i for q=rs. Let R_n be the outer stochastic radius at θ. Then r/R_n≤q≤1. Formula (1) now has the smaller budget (1−q)Σ_S y_i. Its zero-cost pairs are the source marks of a common support face. At zero total budget each irreducible block has constant y, and the circular mass partition yields its regular root polygon.
* Before equality the same calculation gives the energy estimate ½Σ A_ij(y_i−y_j)²≤(1−q)Σ y_i²: multiply Ay≥qy coordinatewise by y and use both stochastic sums. Thus a small stochastic slack restricts transport across levels of a single scalar on *all* rows, regardless of curvature at individual vertices.

## Use with the original Euclidean ordering

Normalize the gauge ball to unit circumradius and let H>0 be an inscribed disk radius. Then a_i=|z_i|≤y_i≤a_i/H. Write S for the first h Euclidean radii, g=a_h−a_{h+1} at a proper cut, L_h=Σ_S a_i, and D=R_S(a). Column balance gives D≥g C_S. The sum of the missing head radii is at most C_S in the original circumradius-one normalization. The entering gauge masses satisfy H y_j≤a_j. It follows that

    D ≤ H R_S(y)+(1−H) C_S ≤ κ L_h+(1−H) C_S,      κ=1−r/R_n.          (2)

This argument holds for a Euclidean prefix even when its gauge values are interlaced with those of the complement. In particular g≤1−H+κ L_h/p for every positive lower bound p on the break probability. When g>l>1−H, (2) also gives D≤κ L_h l/(l−1+H). This replaces the Euclidean deficit by the slack from the stochastic boundary in the existing interval induction.

The disk does not need the unknown rays as input. The Perron polygon is invariant under r_* exp(iθ), r_*=1/s≥r. From any unit vertex its orbit contains the points r_*^j exp(ijθ) after a common rotation. A lower bound 1−E for r certifies a disk by bounding the support of these orbit points in every direction. For a direction bin and an angle panel, use (1−E)^j times a lower cosine bound at the largest distance to jθ. Take a maximum over j and a minimum over bins. In the fixed-point replay there are 256 direction bins, 0≤j≤2n; skip a cosine trial past 1.4 radians. These finite choices only weaken the guaranteed disk. A lower bound x for 1−R_n from the polar stochastic equation gives κ≤(E−x)/(1−x).

## Localization to a prefix

If the first h marks include a representative of every hull vertex, the same construction on just their distinct nonzero rays gives r/R_h≤q_h≤1. Indeed the original hull gauge is exactly linear between the retained rays, since they include all the hull vertices, so it supplies a positive subinvariant vector rMu≤u. The Perron gauge on this shorter mesh still has exact gain on every source row in S. Other rows need no gain identity in (1). Its unit ball has at most h vertices and contains the corresponding orbit disk. Inequality (2) therefore holds with R_h and the disk for this smaller mesh. If a hull vertex lies outside the prefix then a_{h+1} is already at least the available original vertex floor. This yields a rank-dependent alternative with no count of single permutations.

The boundary theorem and (1)–(2) are analytical. Individual finite coverage statements additionally require their specific tables, interval bounds and replays.
