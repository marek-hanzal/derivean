# Spatial offers at year zero

[Version 1](../@simulation/src/initial-mixing-regions/schema/Settings.hpp) takes
the [S07 body](initial-planet.md) centered on the origin, the S01 point order and
the two inventories in kg at each point. Only geometry and source kilograms enter
the [proposals](../@simulation/src/initial-mixing-regions/fn/Propose.cpp).
[Salmon et al. (2011)](credits.md#initial-mixing), equations 2–3, §§4.3 and 5.1, supply the
counter generator. [Deng et al. (2019), Fig. 1](https://arxiv.org/pdf/1904.02407v1#page=18)
motivate incomplete mixing. Their impact calculations track silicate provenance.
The following placement, scale and strength are [game assumptions](seeded-evidence.md#choosing-the-perturbation)
without experimental error bars. They specify initial composition only.

## Replay

Split the unsigned 64-bit seed into the low and high 32-bit key words, in that
order. [Philox4×32-10](../@simulation/src/initial-mixing-regions/fn/Philox.hpp)
uses multipliers 0xD2511F53 and 0xCD9E8D57 and key increments 0x9E3779B9 and
0xBB67AE85 modulo 2³². Use one four-word counter per candidate center.

| Word | Meaning |
| --- | --- |
| 0 | Pair number 0 through 31 |
| 1 | Purpose 0 for an iron donor region, 1 for a silicate donor region |
| 2 | Trial from zero, local to this region |
| 3 | Algorithm version 1 |

For the first three result words u use coordinates (u + ½) 2⁻³¹ − 1. Leave the
fourth word unused. [Accept](../@simulation/src/initial-mixing-regions/fn/Regions.cpp)
the first vector of squared length below one. This samples a ball uniformly in
volume up to the finite word grid. After 128 unsuccessful trials fail the request.
The ideal independent probability per region is (1 − π/6)¹²⁸. A rejection changes
only that region's trial counter.

Scale the accepted vector by 3R/4 where R is the largest S01 corner distance
from the origin in metres. Center selection requires a positive radius with
a normal, finite binary64 square, the same domain used for squared distances. The [S06 angular mesh](hydrostatic-geometry.md#partition)
starts with a regular icosahedron. Its unit vertices on one face have pairwise
dot product 1/√5, so the distance to the face is √((1 + 2/√5)/3) ≈ 0.79465.
Normalizing an edge midpoint moves it outward along its ray. Each replacement
triangle lies on or outside the parent plane. Thus the entire sampling ball is
inside even the coarsest S07 body. This assumes the filled S07 geometry.
The choice of 3/4 leaves room for outer material to intersect regions whose
centers lie deeper. Only occupied tetrahedra can contribute.

Pair number identifies the draws. Actual donor partners follow the spatial
weights and available mass below. Generate all centers once and accumulate in
increasing pair order, iron then silicate. Neither worker nor spatial index enters
a counter or a sum. Retain the settings, version and scenario including resolution
for replay. No center, generator or weight is needed to evolve or display matter.

## Spatial and mass scales

For distance d to a center and support radius L = `lengthMeters`, use
k = max(0, 1 − d²/L²)². This lowest-degree polynomial in squared distance with
unit peak and a double root has zero slope both at the center and at the edge.
Sum the two sets of contributions separately as I and S. The signed preference
f = (I − S)/(1 + I + S) combines every overlap before choosing a donor. The
unit term keeps a lone weak contribution small at its edge. Opposite regions
can cancel. Even at complete overlap |f| ≤ 32/33. There is no angular tiling.

Use 32 centers per purpose as a fixed sampling budget. With L = 3,000,000 m,
the default four-shell, 80-face body's characteristic diameter is about four
support radii. Its longest tetrahedron edge is 4,070 km. A single centroid
sample can miss most of the variation inside a large point. Approximate the
volume mean F of f over each tetrahedron by the four-point rule of
[Hammer, Marlowe and Stroud (1956), §3](credits.md#initial-mixing) with equal weights at
c + (vᵢ − c)/√5 for vertices vᵢ and centroid c. To derive the spacing, a uniform
barycentric coordinate t has density 3(1 − t)² by similar cross sections, so
E[t] = 1/4 and E[t²] = 1/10. The four coordinates sum to one, giving
E[tᵢtⱼ] = 1/20 for distinct indices. The covariance of a uniform position is
therefore Σ(vᵢ − c)(vᵢ − c)ᵀ/20. The four positions match this and the mean.
They integrate quadratic functions exactly. The nonlinear preference has
sampling error, and S01 still stores one uniform state per volume.

The scenario places stronger contrasts in the interior. Use the lowest-degree
rotationally invariant Cartesian polynomial with value one at the origin and
zero on the sphere of radius R, namely 1 − r²/R². Interpolate its vertex values
linearly on the tetrahedron. This is continuous across shared faces, vanishes on
the actual free triangles, and gives the exact mean D = 1 − Σ|vᵢ|²/(4R²)
of that interpolant. For an outer shell of vertex separation h, a piece with
j inner vertices has D = (j/4)(2h/R − (h/R)²), j = 1, 2 or 3. Thus every outer
piece retains positive weight at finite thickness. The weight falls linearly
with h near the face even at fixed angular resolution, where a centroid radius
alone would retain the sag of a flat facet. This prescribed envelope makes no
claim about an actual pressure or mixing law. It never consults S04.

For amplitude A in [0,1] offer A D |F| times the available iron kg if F > 0,
or times the available silicate kg if F < 0. A = 0 returns no requests after
input validation. A = 0.01 limits local withdrawal to less than one hundredth
of that constituent, leaving a small compositional perturbation relative to
the [S07 one-percentage-point control](initial-graph.md#default-graph-and-sensitivity).
The largest possible absolute change in iron mass fraction before rounding is
A D (32/33) times the donating component's original mass fraction. That fraction
comes from the inventory. No prescribed composition is embedded in the generator.

Sort each side by mean squared corner radius and offered kg. On an exact tie,
sort each tetrahedron's four (x, y, z) triples lexicographically in metres and
compare the two ordered lists lexicographically. Equal lists would imply
identical interiors, which distinct occupied S01 points cannot have. This
prevents an array permutation from changing the partner of an equal offer
and thus the incoming specific energy. Point numbers only address the result
in the supplied storage order. Use [S01 compensated totals](matter.md#intersections-and-balances)
in this geometric order.
Scale the larger pool by the smaller total divided by the larger total, then
pair the two lists from the inside outward. This favors similar source depths
without requiring a partner on the same shell. Each request consumes the lesser
remaining amount from both sides. Each step retires at least one source, giving
at most N − 1 requests for N points, O(N log N) work and O(N) storage.
A residual from rounding after one side empties stays unrequested.
The [joint exchange](../@simulation/src/initial-mixing-exchange/fn/Exchange.cpp)
settles the actual paired kg with source energies. A missing positive pool at
nonzero amplitude is an error. Very small supports can miss all samples, and
very large supports can cancel to floating-point precision. Unrepresentable
transfers or unsupported material states must fail the candidate. There is no
retry with another seed or weaker amplitude.

## Reproduction and limits

Run `mise run test-core --only mixingRegions`. The [checks](../@simulation/test/initial-mixing-regions/RegionsTests.cpp)
use [Random123 v1.14.0, lines 27–29](https://github.com/DEShawResearch/random123/blob/v1.14.0/tests/kat_vectors#L27-L29),
the first three centers including a rejection, a rotated regular tetrahedron
and two four-layer synthetic bodies. The 10⁻¹⁵ absolute weight allowance covers
the square root and arithmetic in the single-center identity. Rotation of a
64-center sum allows 10⁻¹⁴. Replay, halving A, doubling positions and L together
and reversing storage with remapped identities require exact kg.

The [equal-offer control](../@simulation/test/initial-mixing-regions/OrderingTests.cpp)
uses a unit icosahedron, seed 42, A = 1 and L = 0.5 m. The two iron sources
at indices 0 and 2 have D = 1/4. Give each four times the other's positive
regional weight in kg. Both then offer the same product. Give every point
1 kg of silicate at (10 + original index) J/kg and iron at 1 J/kg. Reverse
the complete point records and inventories, remap the indices, and require
identical ordered pairs, requested kg and settled kg and J at every location.
At `2bbf974d` an index tie-break changed all nine pairs and moved point 0
from 12.402234192191113 to 11.977084572370524 J with unchanged component kg.
The geometry key gives 12.402234192191113 J in both orders on macOS arm64.

The following CPU measurements used release builds on Apple M3 Max, macOS arm64.
For each resolution prepare the default S07 radial solution, build S06 geometry
with zero empty margin, assemble S01 fields and recover their S04 states. Call
`inventories`, `propose`, `exchange`, assemble the result and run `verify`.
These component checks omit gravity and publication. Use the selected grid for
each run. L is in km in the tables. Keep A = 0.01 unless specified.

### Scale of the resolved signal

At `0faef89a`, let xᵢ be the change in iron kg divided by the original point mass
mᵢ. For each unordered pair whose centroid separation falls in a 500 km bin,
sum 2mᵢmⱼxᵢxⱼ and divide the sum by Σmᵢmⱼ(xᵢ² + xⱼ²) in that bin. A value near one
means similar changes. This finite-body statistic includes the depth envelope,
overlap and joint allocation. The table gives the mass-weighted root mean square
of x and the first bin with similarity below ½ for the four-shell scenario.

| Points | Seed | L | Root mean square | 0–500 km | 1500–2000 km | First below ½ (km) |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 800 | 0 | 3000 | 0.000270 | 0.927 | 0.360 | 1500–2000 |
| 800 | 43 | 3000 | 0.000434 | 0.962 | 0.557 | 2000–2500 |
| 800 | 42 | 1500 | 0.000244 | 0.787 | 0.060 | 1000–1500 |
| 800 | 42 | 3000 | 0.000278 | 0.950 | 0.510 | 2000–2500 |
| 800 | 42 | 6000 | 0.000138 | 0.970 | 0.793 | 3000–3500 |
| 3200 | 42 | 3000 | 0.000297 | 0.962 | 0.490 | 1500–2000 |

For seed 42 independently approximate F by sorting triples of uniform midpoints
(i + ½)/n on [0,1]. Use the four successive gaps from zero to one as barycentric
coordinates. The six continuous ordering chambers have identical volume and the
map from sorted coordinates to the first three gaps has unit determinant, so
this averages over a uniform tetrahedron. Include all n³ triples with multiplicity.
Use the mass-weighted root mean square difference divided by the n = 64 reference
norm. The 32-to-64 difference estimates reference sensitivity. These errors apply
to the dimensionless regional preference before the depth and allocation factors.
The [separate subdivision check](seeded-evidence.md#sensitivity-to-volume-averaging)
measures the effect on iron mass fractions after those factors.

| Points | L | Reference sensitivity | Centroid error | Four-sample error |
| ---: | ---: | ---: | ---: | ---: |
| 800 | 1500 | 0.083% | 48.17% | 10.90% |
| 800 | 3000 | 0.052% | 19.93% | 2.85% |
| 800 | 6000 | 0.030% | 3.10% | 0.27% |
| 3200 | 3000 | 0.029% | 9.65% | 1.19% |

The middle scale retains a resolved local signal on the coarse grid. At half
the radius 86 of 800 points have zero exchange for seed 42. At double the
radius the increased overlap reduces the contrast. The region radius describes
the input support, while the first table measures spatial variation after
projection. The measurement does not validate any particular impact history.

### Material checks

At `cb936f31`, seed 42 and L = 3000 km, recover each point from its actual
volume and internal energy with S04. The last column is the smallest temperature
distance to either endpoint of either component's occupied temperature range at
the recovered pressure. The outer column is the maximum absolute x over the last
shell. The 170 GPa silicate ceiling and phase boundaries remain separate checks.

| Shells | Faces | Requests | Outer change | Minimum–maximum pressure (GPa) | Temperature margin (K) |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 80 | 799 | 0.000617 | 27.211–148.600 | 654.0 |
| 4 | 320 | 3196 | 0.000662 | 27.207–148.600 | 653.8 |
| 8 | 80 | 1759 | 0.000350 | 14.909–156.834 | 393.0 |
| 16 | 80 | 3678 | 0.000187 | 7.779–159.307 | 229.4 |
| 32 | 80 | 7516 | 0.000093 | 3.952–159.894 | 156.6 |
| 64 | 80 | 15193 | 0.000046 | 1.987–160.039 | 125.7 |
| 128 | 80 | 30547 | 0.000023 | 0.996–160.076 | 112.1 |

At four shells and 80 faces, iron spanned 29.91688–30.10694% for seed 42.
Halving A halved the exchanged mass from 4.90646 × 10²⁰ to 2.45323 × 10²⁰ kg.
The range narrowed to 29.95844–30.05347%. In a sensitivity run at `0faef89a` with
only D replaced by one, the outer change reached 0.001726 at four shells and
0.001487 at 64. Both passed recovery. The depth choice has a measurable effect
even when S04 permits the unattenuated result.

At `0faef89a`, repeat with seeds 0 through 255, 42 + 2ᵏ for k from 32 through
63, all bits set, each alternating bit pattern, and 2⁶³. For both 800 and 3200
points, all 292 seeds passed joint settlement and balance. Recovery at the two
extreme changes of each of the four shells passed for all samples. The median
single-thread proposal times alone were 0.401 and 1.606 ms respectively.

Pressure and temperature margins cannot exclude a gap at a phase boundary.
With eight shells and 80 faces, repeat for seeds 0 through 63 and the same 36
bit patterns. Recover the two extremes of every shell and all 240 points of
shell 2 (zero-based), the nearest to the [change of coexisting solid](initial-reference.md#coverage-at-interfaces).
At that revision one of 25,400 recoveries encountered the intersection. Seed
72057594037927978, point 353, had 1.6527180092269252 × 10²⁰ kg iron,
3.8954765646839978 × 10²⁰ kg silicate, 92261043008569520 m³ and
3.5326422144683074 × 10²⁷ J. Use this as a material recovery control without
altering the spatial inputs. A separate out-of-range case uses four shells,
80 faces, seed 8 and A = 1. Point 0 has no occupied solution in the supported
pressure range. No fixed A can certify every scenario and mesh.
