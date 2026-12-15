# The stochastic realization order is the exact vertex-count obstruction

Private ordinary Perfect–Mirsky research proof for review. In the [common cut argument](SMALL-ORDERS.md), the first question is how many high-radius coordinates any putative exterior eigenvector must have. A classical stochastic eigenvalue region answers the vertex-count part exactly. The count can then be combined with any independently established lower bound on the radii of the vertices.

## An equivalence

Write Θ_k for the eigenvalue region of real row-stochastic matrices of order k. For nonreal λ, the least order of a row-stochastic realization equals the smallest possible number of vertices of a nondegenerate polygon K with λK contained in K. The statement concerns polygons in the complex plane with nonempty interior. Indeed, the hull of the coordinates of a nonreal eigenvector is invariant by convexity of the rows. It cannot be a point or a segment, since multiplication by nonreal λ would change the direction of a nonconstant segment. Conversely, list the distinct vertices and choose a convex representation of each rotated and scaled vertex in that list. These rows define a stochastic realization at the number of vertices. Padding by fixed states handles any larger order.

Consequently, a doubly stochastic eigenvector having k hull vertices forces λ in Θ_k. No assumption on support, interior coordinates, diagonal entries, or simplicity is needed. The stochastic matrix on the vertices may have nonuniform column sums. The later radial-cut inequalities still use the original doubly stochastic matrix.

## An angle-panel test without finding any polynomial root

Let x and y be the neighboring fractions around the argument α in turns at order k. Write q and s for their denominators, labeled so q < s, with x the endpoint of denominator q. Let m = floor(k/q), u = 2πq|α−x| and v = 2πs|α−y|/m. The outer stochastic radius ρ solves

    ρ^q sin v + ρ^(s/m) sin u = sin(u+v).

This is the polar form of the boundary theorem of Kirkland, Laffey and Šmigoc. To verify the branch, reflect if needed so x < y. On the boundary arc write the Ito equation as z^q = β + (1−β)z^(q−s/m) times the phase which makes the second summand equal z^q at the s-endpoint. On the interior the phase choice is continuous and discrete. The arguments of the two nonconstant vectors, taken from the positive real axis, are u and u+v. The sine rule gives β = ρ^q sin(v)/sin(u+v) and 1−β = ρ^(s/m) sin(u)/sin(u+v). Equivalently use Theorem 4.3 with the lift chosen at the s-endpoint. For the sector incident to 1 the boundary is the ordinary chord. On an open sector used in the test the sines of u and v are positive, so the left side is strictly increasing with ρ. [Published boundary theorem](https://doi.org/10.1016/j.jmaa.2020.124332) · [Theorem 4.3 and the exceptional branches](https://arxiv.org/pdf/2005.02452)

Let 1−r ≤ E come from the available original PM polygons on a closed panel. Because q+s>k and q≥1, s/m≥1. For a≥1, (1−E)^a ≥ 1−aE. Thus a sufficient strict test that the whole open panel has r above the stochastic boundary is

    sin(v)(1−cos u) + sin(u)(1−cos v)
        > E [q sin v + (s/m) sin u].

The checker finds the containing Farey pair with exact integer division and tests the displayed inequality with outward Taylor bounds. For each angle in [l,h] with 0≤l≤h≤3 it uses sin ≥ l max(0,1−h²/6), sin ≤ min(1,h(1−l²/6+h⁴/120)), and 1−cos ≥ (l²/2)max(0,1−h²/12). The underlying bounds apply pointwise and are rounded outward. Values above 3 are skipped. The k-state regions are nested, hence a successful test gives a single lower bound k+1 for the common proof. The code only tries this from depth three onward. Rational sector endpoints of the original order are already covered by PM polygons.

## What changes in the finite proof

The comparison adds **14 full denominator groups**, equivalent to **56 order–sector incidences** from 22 through 31. The cumulative coverage of the common proof rises from 437 to 451 of 696 groups, or from 2,304 to 2,360 of 3,194 incidences. At order 31 it rises from 150 to 151 of 153. The group (11,21) passes in 16 dyadic panels, 10 using the finer induction. At its former stop, panel 525 of 1024, the required vertex count rises from 15 to 21. The other two groups there are (3,29) and (16,19). The first still stops at panel 492 of 1024 with the new insertion alone. These counts refer to simplification of the existing project proof.

The compact [passing ledger](vertex1426-pass.txt) lists maximum order, denominators, successful leaf count and finer leaf count. Use the existing [common kernel](prefix1421.cpp), the [insertion](vertex1426.inc) and [replay](vertex-pass.py) together. The replay verifies the base source hash, compares the full output of every claimed group, and independently counts the order incidences by padding. The shared desktop screening covered 258 of the 259 older residual groups, with receipt IDs 2ab28c5dab6749b0 and 0981d83c3f354d50. The remaining (16,19) group was tested separately on its known hard panel with the strengthened rank-16 baseline and still stopped. The passing ledger uses the published baseline throughout. Screening and independent mathematical review play different roles. No manuscript wording changes are included here.
