# Initial compression at prescribed entropy

[The S07 query](../@simulation/src/isentropic/fn/RecoverIsentrope.hpp) accepts
Fe and Mg₂SiO₄ masses in kg, occupied volume V in m³, specific entropy s₀ in
J/(kg K) and a pressure estimate in Pa. It returns pressure in Pa, internal
energy in J and a numerical estimate of the isentropic bulk modulus in Pa.
S07 uses this slope for its next geometry proposal. Every proposed volume
requires a new equilibrium. Once motion starts, [the energy inventory](motion-state.md)
determines entropy and temperature.

## Pressure and phase selection

Keep constituent masses fixed. Use [S04](thermodynamics.md) in the occupied
domain. At pressure p the [entropy solve](isentropic.md) supplies temperature,
phase shares and the sums V(p,s₀) and U(p,s₀). The pressure residual is
V(p,s₀) − V. A positive residual calls for compression. [Benjelloun, Table 1
and equations 22–27 and 49](credits.md#equilibrium-of-condensed-mixtures)
give dU = −p dV at constant entropy and c² = (∂p/∂ρ)ₛ. With ρ = M/V this gives
Kₛ = −V (∂p/∂V)ₛ = ρ c². This equilibrium response allows both thermal
exchange and changes of the phase masses.

[The pressure search](../@simulation/src/isentropic/fn/RecoverIsentrope.cpp)
uses the finite hint only to choose the first trial in the common pressure
range. If unsupported, try both ends and interior dyadic subdivisions through
32 parts until a supported point is found. The first pressure increment is
h = max(10⁴ Pa, 10⁻⁶ p) toward the requested volume. Subsequent secants
require a decreasing volume and an estimate inside the remaining interval.
On overshoot test the corresponding pressure limit once. Bisect at least every
fourth iteration, splitting first at the solidus intersection if crossed.
[Brent (1971), §§2–3](credits.md#equilibrium-of-condensed-mixtures) motivates
safeguarding the interpolation. The periodic rule follows the S04 solver.

At all later pressures try [local entropy recovery](../@simulation/src/isentropic/fn/LocalEntropy.cpp)
from the previous supported temperature within this call. This is the same
short secant or exact solidus share as in the [acoustic calculation](motion-state.md#acoustic-restriction).
The target remains s₀ throughout. Failed local trials return to the general
entropy solve. Never accept a trial beyond its temperature or pressure limits.
A missing side restricts the search to the covered side. A gap between two
covered bounds fails. A scan can miss a narrow or disconnected interval.
The algorithm targets the continuous stable branches of S07. Failure to
recover a state gives no proof of absence on other branches.

Require the entropy checks and a volume discrepancy at most 8 binary64
epsilons times V, one quarter of the S04 inventory allowance. At Kₛ = 800 GPa
this gives about 0.00142 Pa from volume rounding alone, leaving room for
entropy inversion and recovery of the published U. Stop after 256 trials
or when the next pressure is unrepresentable. A small bracket alone never
qualifies a solution. Different initial hints can change the last bits within
these budgets. Use the same ordered geometric iterations for reproduction.

At an ordinary root evaluate −V Δp/ΔV on both sides at p ± h, taking the
larger positive slope at kinks. Use one side if the other exceeds coverage.
Fail on an unresolved slope or when both probes are unsupported. This is a
finite difference for a numerical iteration. It cannot resolve a branch
much narrower than h. The [motion restriction](motion-state.md#acoustic-restriction)
also probes the outgoing waves on either side of the three-state point.

### Two solids and melt

At the [silicate intersection](mixture.md#two-solids-and-a-melt), entropy
and pressure alone can leave a free phase share. [The section solver](../@simulation/src/isentropic/fn/EntropySection.cpp)
uses Benjelloun equations 39–44 twice at the common pressure and temperature.
Let A, B and C denote the two solids ordered by increasing entropy and the
melt endpoint with residual periclase. Include Fe in every endpoint sum.
For any two endpoints i and j enclosing s₀, form the mass share

```text
x = (s₀ − sᵢ) / (sⱼ − sᵢ).
```

Weight all properties by 1 − x and x. The constant-entropy section of the
triangle has ends on AC and either AB or BC. Denote their volumes by V₁
and V₂. For a requested volume between them, the share of the second end
is (V − V₁)/(V₂ − V₁). Recompute the complete mixture sums and check both
constraints. For an outside request use the closest end only for the signed
pressure residual. A simultaneous Fe transition or indistinguishable section
ends leave the split unresolved. In the interior p and T stay fixed while
the phase shares vary. Kₛ is exactly zero and U changes by −p ΔV. The query
uses the section slope at its ends too. Outside the section the regular
branches have positive stiffness.

The two isolated **entropy extrema** are single vertices. The ordinary
pressure and entropy query already resolves each one. The section calculation
also returns its unique phase and energy. At these vertices the zero-width
section admits no finite volume redistribution. Use the regular one-sided
slopes for Kₛ.

Just inside an extremum the two section volumes can round to the same
binary64 number. A trace mineral can also leave the entropy endpoints
indistinguishable. A phase choice at this precision would be arbitrary.
When the exact section is ambiguous, evaluate the nearest representable
pressure on each side independently. On a stable branch V decreases with p.
Only if the target lies above both volumes or below both volumes by more
than the full S04 volume budget (32 epsilons of V) continue on the indicated
side, using that neighbour's actual pressure and state. Otherwise retain
the ambiguity. No phase share or modulus is assigned to an unresolved split.

## Reproduction and error scales

Run `mise run test-core --only motionMaterial`. The [volume tests](../@simulation/test/motion-material/IsentropicVolumeChecks.cpp)
use 0.3 kg Fe and 0.7 kg Mg₂SiO₄ and the 0 Pa, 2400 K condensed reference.
At 15.520, 84.013, 148.540 and 170 GPa and at the [24 GPa liquidus](motion-state.md#independent-checks)
and ±0.01 K, recover pressure and energy from volume. Replay V,U through
the general S04 inverse and compare p, T, density, entropy and phase masses.
The pressure target is 0.01 Pa. The 10⁻⁶ J allowance at 1 kg covers a
256-epsilon internal-energy scale near 10⁷ J and inversion roundoff.
At 1507 Pa start from a vacuum hint. The entropy exceeds occupied coverage
at 1506 Pa. Compression beyond the 170 GPa silicate ceiling must fail.

For strain ε = ±2⁻²¹ use an independent S04 inverse at V(1 + ε), U − p V ε.
Compare −Δp/ε with the fixed-entropy solve and with its returned modulus.
The [one-sided refinement](motion-state.md#independent-checks) establishes
first-order convergence. Allow 10⁻⁵ relative for first-order differences and
pressure inversion over signals above 43 kPa. The largest measured relative
difference was 6.64 × 10⁻⁷ or less. Check the remaining energy against
Kₛ V ε²/2 using each side's independent modulus. The 2 × 10⁻⁷ J allowance
covers rounding of the 1 kg energies and p V at the few tens of MJ scale
and the 8-epsilon volume residual. The largest discrepancy was 3.73 × 10⁻⁸ J.

At s₀ = 1064.17958121637 J/(kg K) the intersection pressure p* is
140179993053.60336 Pa and T is 4773.999074 K. Generate the two regular
states at p* ± 1 Pa. Their mean volume is 0.000166189003664 m³. At the
mean and relative offsets ±10⁻⁶, require p* and Kₛ = 0. Compare energy
to the lower-pressure state plus constant-pressure work within 64 epsilons
of U for the two phase combinations and work arithmetic. The omitted
curvature over the 1 Pa approach is of order V (1 Pa)²/(2 Kₛ), below
10⁻¹⁵ J. Recover both exterior pressures within 0.01 Pa and require Kₛ > 0.

### Physical pressure limits

At the occupied minimum use 1 kg pure [iron](iron.md) at 298.15 K and
1.62929603264 × 10⁻⁶⁰ Pa or 1 kg pure [Mg₂SiO₄](forsterite.md) at 1900 K
and 10.4 Pa. Start at 1 GPa. Recover the exact endpoint and a positive
one-sided modulus. At the same entropy compress by one part per million
and require a pressure rise. Expansion by that amount must fail.

At `c060a34a` count iterations of the pressure loop for the rejected expansion.
The Fe case took all 256 iterations and Mg₂SiO₄ took 80. Testing each limit
once on overshoot reduced both to three. An unsupported temperature at that
pressure still requires a search on the covered side. Neither law permits
the zero-pressure reference as an occupied state.

### Crossing a section that collapses under rounding

The [vertex checks](../@simulation/test/motion-material/IsentropicVertices.cpp)
use 1 kg pure Mg₂SiO₄. At p* the cold and hot entropies are 297.89626084821526
and 645.66163289935503 J/(kg K). Compare the moduli with the independent
±2⁻²¹ work calculation above. The two estimates were 644.396 and 791.287 GPa,
within 5.1 × 10⁻⁷ relative of the control. Move each entropy one representable
step toward the intermediate solid. Generate V at 130 and 150 GPa in turn,
using the opposite pressure as the hint.

Repeat with 0.30 kg Fe and 0.70 kg Mg₂SiO₄. The endpoint entropies are
821.7960558613955 and 1065.2318162971933 J/(kg K). For both compositions
at p* and the hot vertex volume, one entropy step below the hot endpoint
makes both section volumes round together on macOS arm64. Require
`ambiguousState` there and a regular solution on each crossing.

At `c060a34a` both crossings failed from each side. The same failure occurs
with a condensed reference of 2397.2322053155085 K giving
645.6616328993548 J/(kg K) and V = 0.00019445381839561655 m³ at 150 GPa.
The corrected pressure differed by 0.00058 Pa. The extreme entropy values
themselves passed the public inversion before the change. The direct section
calculation had rejected both. With 1 kg Fe plus 10⁻²⁰ kg Mg₂SiO₄, even
the extreme totals coincide. Test that the exact query stays ambiguous
and both crossings still recover regular states. These are arithmetic
stress cases, independent of any claim about achievable planetary pressure.

### Acoustic probes at the intersection

A displaced pressure sample can fall exactly at p*. At fixed entropy there is
no unique density inside the three-phase section. The [acoustic calculation](motion-state.md#acoustic-restriction)
uses the general entropy query at p*. If ambiguous, end the incoming interval
at the nearest representable pressure on its original side. When a second
interval follows, start it at the nearest representable pressure on the
other side. Use the actual pressure differences. The intervening density
jump at fixed pressure has zero stiffness. These two regular states define
slopes only, leaving the central V and U unchanged. An ambiguity elsewhere
still fails. No nearest phase is assigned to the physical inventory.

At `2c586429` use the 1 kg, 30% Fe, 2400 K reference above. With
p = p*/(1 + k × 10⁻⁶) for k = −2, −1, 1, 2, the displaced sample at
p + k h landed exactly on p*. All four [probe checks](../@simulation/test/motion-material/AcousticProbes.hpp)
and all four [inventory recoveries](../@simulation/test/motion-material/MotionMaterialTests.cpp)
failed. For k = −1, use V = 0.00016618645290300427 m³ and U = 6377475.1897596624 J.
The recovered pressure is 140180133233.7366 Pa. Dropping this probe direction
would select 9727.051 m/s, missing the faster outgoing slope of 10505.801 m/s.

Compare the central regular response and, for |k| = 1, the regular response
at the second probe with the [independent work displacements](motion-state.md#independent-checks).
Use strains ±2⁻²³ and ±2⁻²⁴ to keep each pressure change below 90 kPa,
within the 140 kPa separation from p*. Halving changed the speed by less
than 0.00020 m/s. All four signals agreed with the faster available control
to 0.0031 m/s, within the same 0.05 m/s first-order allowance.

For a coverage check vary the Mg₂SiO₄ mass share over 0.01, 0.5, 0.7,
0.9 and 1. For each mixture divide its entropy jump at p* into 100 equal
parts and test each interior value. At each of the four central pressures
also test the adjacent binary64 pressures on both sides. All 5940 probes
returned finite positive signals on macOS arm64.

### CPU measurements on macOS arm64

At `bd2d0a74` interpolate between the same two exterior volumes with fractions
−0.03 through 1.03 in steps of 0.01. Use hints of 120 GPa, p* and 160 GPa,
and total masses 1 and 3.965894 × 10²¹ kg. Across 642 cases S04 replay
differed by at most 0.00351 Pa and 2.98 × 10⁻¹¹ J/(kg K). Within the
section the constant-pressure work error was below 1.53 × 10⁻⁸ J/kg.

Repeat the [1530 hot mixtures and 292 broader states](motion-state.md#independent-checks).
For the former use pressure hints 1.00001 p, 1.01 p, 80 GPa and 0 Pa and
for the latter 1.01 p and 80 GPa. Across both groups pressure differed by
at most 0.00223 Pa from the imposed pressure and 0.00907 Pa from subsequent
motion recovery. With hint 1.00001 p, mean CPU time per inversion fell from
194.17 µs at `7d0f3b60` to 64.51 µs after sharing local entropy recovery.
The 1530-case run including forward and reverse checks took 0.60 and 0.40 s
wall time, with 2.33 and 2.30 MB peak process memory on the shared machine.

For the projected columns of `0e187f25` before spatial relaxation take four
shells and zero margin. At 200, 800 and 3200 points change each volume by
relative amounts 0, ±2⁻³⁵ and ±2⁻²¹, keeping its actual component masses,
common reference entropy and original pressure hint. At `bd2d0a74` all
21000 inversions and subsequent motion recoveries passed. Differences
were at most 0.00759 Pa and 1.17 × 10⁻¹⁰ J/(kg K). A 3200-point inversion
pass used 0.144–0.204 s CPU. These are isolated material costs.

These checks share the S04 component laws. The [separate measurements](motion-state.md#material-evidence-withheld-from-calibration)
test pure-liquid compressions only. The hot mixture, its three-state section
and the extrapolated high-pressure silicate law lack matching validation.
