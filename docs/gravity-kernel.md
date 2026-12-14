# Gravity of one finite material volume

[`tetrahedronGravity`](../@simulation/src/gravity/fn/TetrahedronGravity.hpp) reads four [S01 corners](matter.md#committed-inventory) and a positive mass M. For the probe P, write **r** = **y** − **P**, r = |**r**| and ρ = M/V in kg/m³. The isolated Newtonian potential is −Gρ ∫ᵥ 1/r dV in J/kg and the acceleration is Gρ ∫ᵥ **r**/r³ dV in m/s². Both vanish at infinity. This instantaneous weak-field law uses the central [CODATA value](credits.md#physical-constants-and-blackbody-color) of G. Its measurement uncertainty scales both quantities. It does not enter the numerical error budget.

The stored tetrahedron has uniform spatial density. No material phase, equation of state, time, world origin, spatial index or surface reconstruction enters the integral. The result is a field at a point. Averaging over a second body, applying forces and accounting for binding energy are separate operations.

## Face reduction and signs

Use outward normals **n** and counterclockwise edges when seen from outside. This fixes two sign ambiguities in [Periyandy and Bevis](credits.md#gravity-of-one-uniform-tetrahedron). Their equation 10 prints the positive kernel while equation 11 gives the negative potential for outward normals. The outward flux in equations 9 and 22–23 gives +4π inside, opposite to the sum printed in equation 21. We use the flux as written in equation 9 throughout.

Define h = **n** · **r** on a face and I = ∫ᶠ 1/r dA. Taking derivatives in **y** gives div(**r**/r) = 2/r and ∇(1/r) = −**r**/r³. The divergence theorem then gives

- Φ = −Gρ Σ hI / 2.
- **g** = −Gρ Σ **n** I.

Removing a ball of radius b around a singular probe leaves inner surface terms bounded by 4πb² and 4πb respectively. Both vanish as b tends to zero, including any fraction of the ball inside a boundary. This justifies applying the same formulas on either side and on the boundary.

In the face plane, div((**r** − h**n**)/r) = 1/r + h²/r³. The outward conormal of an oriented edge is **t** × **n** for unit tangent **t**. Thus

- I = **n** · Σₑ ((**r**ₑ × **t**ₑ) Lₑ) − hΩ, measured in metres.
- Lₑ = ∫ₑ ds/r is dimensionless. For endpoint distances a and b and edge length ℓ it equals log(1 + 2ℓ/(a+b−ℓ)).
- Ω = ∫ᶠ h/r³ dA is the signed solid angle in steradians. For rays **a**, **b**, **c** to the face vertices, with lengths a, b, c and face area A, the [triangle formula](credits.md#gravity-of-one-uniform-tetrahedron) gives Ω = 2 atan2(2Ah, abc + a **b**·**c** + b **c**·**a** + c **a**·**b**).

The same oriented edge integral enters two faces with opposite signs. The signed triple product divides the sums by the oriented volume, correcting the winding once if the input is reversed. Compute edges directly from the corners. The nearest face vertex supplies h and the nearer edge endpoint supplies **r**ₑ. This keeps small offsets local. Each face uses the actual determinant 2Ah, avoiding subtraction of nearly parallel long rays.

The product hΩ vanishes at h = 0 since |Ω| ≤ 2π. The other part of I remains, even on a face. For a+b−ℓ > ℓ/4 the subtraction loses at most a factor of five relative to a+b. Otherwise integrate along the line with transverse distance p = |**r**ₑ × **t**ₑ|. The same Lₑ equals asinh((**b**·**t**)/p) − asinh((**a**·**t**)/p). This avoids division by a rounded zero in the logarithm. At p = 0 the entire vector term is zero by its O(p log(1/p)) limit, including at a vertex. The probe never moves and no physical softening is applied. These limits concern potential and acceleration only.

## Distant field and error

Let C be the vertex mean, R the maximum distance of a corner from C, D the distance between P and C. Form differences relative to a corner before averaging. A small source can lose its centroid offset if an absolute planet coordinate is rounded first. Convexity bounds the distance of all matter from C by R.

At D ≥ 20R the external field is smooth enough for the positive [46-node tetrahedral rule](credits.md#gravity-of-one-uniform-tetrahedron). Each node uses barycentric coordinates of the original corners. Its weight is a fraction of M. No quadrature point survives a call. Exactness through degree eight includes the mass, centroid and second moments. The core suite checks every homogeneous degree-eight monomial against 6 ∏ kᵢ! / 11! for exponents summing to eight, obtained by successive integration over the unit simplex. Multiplication by powers of Σ λᵢ = 1 covers all lower degrees.

For the truncation bound, put q = R/D ≤ 1/20, t = |**y** − **C**|/D and θ the angle between the source and probe rays from C. In units of D the inverse-distance kernel is (1 − 2t cos θ + t²)⁻¹ᐟ². It factors into the two binomial series in t exp(±iθ). The absolute value of each coefficient is bounded by the coefficient with both phases zero, hence by 1. For the acceleration, use exponent −3/2 and multiply by the difference of the unit probe ray and t times the unit source ray, up to sign. The norm of coefficient n is at most the sum of coefficients n and n−1 of (1−t)⁻³, equal to (n+1)². Each term including tⁿ is a homogeneous polynomial in the source displacement by direct expansion of the quadratic kernel.

The exact volume mean and the positive normalized rule each have mean squared source displacement Σᵢ |**v**ᵢ − **C**|² / 20 ≤ R²/5, by the degree-two simplex moments. Hence each mean of tⁿ is ≤ qⁿ/5 for n ≥ 2. Through order eight the two evaluations agree in exact arithmetic. Bounding both remainders gives

| Absolute error in exact arithmetic | Upper bound at the switch |
| --- | --- |
| Potential divided by GM/D | (2/5) q⁹/(1−q) ≤ 8.23 × 10⁻¹³ |
| Vector norm of acceleration error divided by GM/D² | (2/5) Σₙ₌₉…∞ (n+1)² qⁿ ≤ 8.32 × 10⁻¹¹ |

This also bounds the magnitude error. The inward component of the true acceleration in these units is at least (1−q)/(1+q)³, giving an angular error below 1.02 × 10⁻¹⁰ rad for this one distant source. Directions of cancelling sums require separate absolute checks. These bounds exclude binary rounding and any error in representing a physical body by tetrahedra.

## Floating-point limits

Normalize displacements by R in the surface calculation and by D in quadrature. Recover units with GM divided by this length and by its square. If D² overflows, compute D with a scaled norm. If GM is subnormal, divide G by the length before multiplying by M. Require normal positive scales, finite outputs and strictly negative potential. Unresolved geometry or arithmetic returns an error to the caller. The kernel expects S01 validation. As a secondary check, the absolute triple product must be normal and exceed 192 machine epsilons times R³. This is six times the S01 volume threshold with a smaller length than the bounding diagonal.

Cancellation in the face formula worsens as the source flattens or the probe recedes. Let B = max(R, D). An edge term has scale R at distance B, while the acceleration sum has characteristic scale V/B². The potential sum has an extra factor of B in both. Use 6V/(RB²) as a conditioning indicator. Below 2⁻¹⁸ recompute the full surface integral from the input corners with [113 significand bits](credits.md#gravity-of-one-uniform-tetrahedron). The binary64 path thus budgets about 18 bits for volume and distance cancellation before factors from geometry and logarithms. This is an engineering filter. It cannot certify every sliver or recover geometric detail already lost in binary64 input. The wider calculation has a substantially higher cost.

## Independent checks

Run `mise run test-core --only gravityKernel` on the integrated tree. [The suite](../@simulation/test/gravity-kernel/GravityKernelTests.cpp) uses the wedge 0 ≤ z ≤ y ≤ x ≤ 1 m of density 1 kg/m³. The expected numbers factor out the independently read CODATA constant. Absolute tolerances include zero components.

At the origin substitute (x,y,z) = (u,us,ut) with 0 ≤ u ≤ 1 and 0 ≤ t ≤ s ≤ 1. The Jacobian u² leaves the integrands −u/√(1+s²+t²) and (1,s,t)/(1+s²+t²)³ᐟ². Integrating first in u and then over the triangle gives, for A = asinh(1/√2) and B = asinh(√2)/√2,

- Φ/G = (π/12 − A)/2.
- **g**/G = (π/12, B − A, asinh(1) − B).

For the thin wedge replace the upper limit on t by δs and divide the integrals by δ to preserve mass. With J = atan(δ) − atan(δ/√(2+δ²)) and K = asinh(√(1+δ²))/√(1+δ²), the integrals give Φ/G = (J − asinh(δ/√2))/(2δ) and **g**/G = (J/δ, K − asinh(δ/√2)/δ, (asinh(1) − K)/δ). At δ = 2⁻⁴⁰ the tests use the constant and linear terms. Omitted terms start at δ². A rotation with orthogonal integer columns of length three preserves the thin height in the input. S01 accepts it. The separate translated control exercises all 24 vertex orders at a triple length and ninefold mass, so potential triples and acceleration only rotates.

A regular tetrahedron uses the four corners (±1, ±1, ±1) m with positive sign product and density 1 kg/m³. Rotations around its symmetry axes force the central acceleration to vanish. For potential, each of the four radial cones has height h = 1/√3. Divide its base into three equal sectors of apothem a = √(2/3). Radial integration in a sector leaves ∫ (√(h²+a² sec² θ) − h) dθ from −π/3 to π/3. Multiplication by −12h/2 gives Φ/G = 2π/3 − 4√2 asinh(√2).

The other numerical values come from direct radial integration over four **signed** cones with the probe as apex. For u,v ∈ [0,1] take base points (1,u,uv), (u,u,uv), (u,uv,uv), (u,uv,0). Their oriented heights including area factors are H = 1−P_x, P_x−P_y, P_y−P_z, P_z respectively. For each base ray **r** the volume Jacobian at radial fraction w is Hu w². Integrating in w leaves Hu times −1/(2r) and **r**/r³. A zero-height cone contributes zero. Negative cones cancel exterior space.

For the probes at P_z = ±10⁻⁸ m, the bottom cone needs an extra radial integral. Split its base into triangles between the foot beneath P and each edge. At a linearly parameterized edge point let **s** be the in-plane displacement from the foot, L = |**s**|, Z = P_z and W = √(L²+Z²). Integrate from foot to edge before applying quadrature along the edge. Multiply each of the following by Z times the absolute planar determinant of **s** and the edge vector.

- Potential uses −(W−|Z|)/(2L²).
- Tangential acceleration uses **s** (asinh(L/|Z|) − L/W)/L³.
- Normal acceleration along +Z uses −Z (1/|Z| − 1/W)/L².

Using [Gauss–Legendre integration](credits.md#gravity-of-one-uniform-tetrahedron) in 51 decimal digits, with 80 then 128 nodes per remaining interval, the largest change in any expected value divided by G was 2.59 × 10⁻¹⁸ or less. Without resolving the bottom cone it reached 1.24 × 10⁻⁷ near the face. The 2 × 10⁻¹⁴ absolute budget for the unit wedge allows rounding in a small number of transcendentals and their weighted sums. At the edge and vertex, a displacement of order 2⁻⁴⁶ m permits a 4 × 10⁻¹² acceleration difference for the logarithmic limit. At the distance switch D = √350 m, the two probes differ by 10⁻¹¹ m from the tabulated location. The tolerances include this displacement and cancellation on the surface side. Beyond the switch the larger-distance controls use about 5 × 10⁻¹⁴ of the characteristic fields to allow for summing 46 terms. The two exponent-range tests exercise arithmetic only.

## Conditioning and cost

A separate local sensitivity check compared the result with the same surface law evaluated in 113 bits in metres, without length normalization. This measures rounding and the change of numerical method. The signed-cone and closed-form controls above check the law independently. For 100 orientations at each perpendicular height of 1, 10⁻², 10⁻³, 10⁻⁴, 10⁻⁵, 10⁻⁶, 10⁻¹⁰ and 10⁻¹² m, take a right triangle of unit legs and place the fourth vertex above a point with both local coordinates in [−1,1] m. Probe a vertex, edge midpoint, base interior and rays from C at D/R = 0, 0.1, 0.9, 1, 2, 5, 10, 19.999, 20.001, 25 and 10⁵. In 11,200 evaluations with seed 469 the maximum differences were 1.58 × 10⁻¹⁰ in units of GM/B and 1.71 × 10⁻⁹ in units of GM/B², both at height 10⁻⁵ m. These are sample maxima. They do not bound absolute errors for arbitrary geometry.

The calculation uses fixed local storage and reuses the six edge vectors and six pairwise ray products within one call. On macOS arm64 with release optimization, compare against the original evaluation on the unit wedge and its 2⁻⁴⁰ variant. Use mass 1/6 kg and P = (0.5, (index modulo 256)/256, 0.125) m. Alternating the two builds for 21 batches, then taking the median of three runs of the median process CPU time per call gave 171.1 → 152.1 ns for 150,000 ordinary calls per batch and 72.15 → 69.26 µs for 300 wide calls per batch. A separate comparison found identical result bits on 100,000 ordinary and 1,500 thin probes. Whole-inventory cost depends on how many sources require wide arithmetic.
