# Mutual gravity between groups of material volumes

The automatic [mechanical integral](gravity.md#mechanical-results) keeps the
[direct calculation](gravity-interaction.md) through 64 volumes, for self energy
and whenever a spatial pair cannot meet the error bound below. A binary
[dual tree walk](credits.md#mutual-gravity-of-spatial-groups) opens the larger
sphere until both leaves resolve directly or the two nodes interact once.
A self visit descends into the two self visits and one cross visit. Each
unordered pair occurs exactly once. The point query is unchanged.

## Finite moments

Let A and B have mass centers separated by **D** from A to B. For local
positions **x**, **y** the mutual energy is the integral of
−G / |**D** − **x** + **y**| against both mass elements. In
[Dehnen's equations 46–48](credits.md#mutual-gravity-of-spatial-groups)
truncate by total degree p = 14. The regular harmonic of degree n and mode m
is the coefficient of tᵐ in P(**x**)ⁿ/n!, where
P(**x**) = z + (x+iy)t/2 − (x−iy)/(2t). By the
[simplex moment identity](gravity-interaction.md#quadrature-and-rejection),
its integral over a tetrahedron of mass M is the same coefficient in
6M/(n+3)! times the complete homogeneous polynomial of degree n in the
four corner projections. The convolution sums these exact volume moments
against conjugate irregular harmonics of **D**, with sign (−1)ᵏ for
degree k of B. Project both local fields onto every original volume. The
half sum of the two projections gives the energy in joules.

Translation and rotation derivatives give force in N and moment in N·m.
The latter uses the node origin, then removes the centroid arm to give
the intrinsic couple. The expansion centers also move. Their derivative
cancels the offset derivative order by order except at total degree p.
Differentiate that shell in **D** and apply the opposite forces to A and B
in proportion to member masses. This is a uniform acceleration in each
node, as in [Marcello, equations 15–17](credits.md#gravity-of-pairs-of-finite-volumes).
The truncated scalar is invariant under common translation and rotation
at each degree. Thus its derivatives conserve total force and total moment
including all intrinsic couples, without balancing the final sum.

## Admissibility

Require q = (Rₐ + Rᵦ)/D < 1 where D = |**D**| and each radius encloses
all corners. For every member pair bound E[(|**x**|+|**y**|)ᵖ] by H,
the binomial sum of the two nodes' largest single-member mean powers.
The [46-site rule](credits.md#gravity-of-one-uniform-tetrahedron) integrates
even powers through eight. Extend with the squared radius of that member
about the node center per two orders. Cauchy–Schwarz bounds odd powers by
the geometric mean of neighboring even powers.

In units Gmₐmᵦ/D² the force term of degree n is bounded by (n+1)
times (|**x**−**y**|/D)ⁿ. Sum from p and allow one more degree-p term
for the center derivative. The inward force is at least 1/(1+q)² in
these units. Require

    (1+q)² [(1+p(1−q))/(1−q)² + p+1] H/Dᵖ < 10⁻⁴.

This also covers the energy remainder and intrinsic torque in units of
pair force times the member's own radius. Cancellation can magnify relative
errors of total force and of near-zero couples. This is a truncation bound
in exact arithmetic. Neither input quantization nor rounding is included.
