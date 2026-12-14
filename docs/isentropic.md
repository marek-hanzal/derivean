# Inverting a condensed mixture at fixed pressure and entropy

[The pressure and entropy query](../@simulation/src/isentropic/fn/Isentropic.hpp)
returns an occupied equilibrium for the actual component masses in kg, pressure
in Pa and specific entropy in J/(kg K). [The initial scenario](initial-planet.md)
computes the reference entropy once and [the shell solve](hydrostatic.md)
requests a state at each trial pressure. A failure supplies no state. The query
neither evolves the inventory nor prescribes the entropy of any component.

## Entropy balance

Use the [S04 component contract](thermodynamics.md) and its assumption of
immiscible, nonreacting matter in mechanical and thermal equilibrium.
[Benjelloun, §§4–5, equations 22–27 and 41–44](credits.md#equilibrium-of-condensed-mixtures)
gives the additive balances and the phase-change identities. At common p and T,
with masses mᵢ, total mass M, specific quantities sᵢ, uᵢ and vᵢ,

```text
s = Σ mᵢ sᵢ / M          U = Σ mᵢ uᵢ          V = Σ mᵢ vᵢ
```

All phases retain the [Fe](iron.md#one-potential-per-branch) and
[Mg₂SiO₄](forsterite.md#common-potential) reference offsets. The liquid,
crystalline and partially molten branches within each component share one
reference. Shifting component i by a constant cᵢ in specific entropy adds
mᵢ cᵢ/M to both the local and reference entropy at fixed composition. Its value
cancels. Mixing entropy, excess energy, reactions and vapor are outside this model.

On a stable continuous branch the first law at fixed pressure gives
T ds = dh = cₚ dT. With cₚ positive and T positive, s increases with T.
This also covers a unique partial melt returned by the component law. Its
phase masses and volumes already include the partition at that temperature.

At a jump, let s⁻ and s⁺ be the **whole mixture** specific entropies with
every transitioning constituent on its lower or upper limit respectively.
Both inventories are at the same p and T. With just one free constituent j,

```text
s⁺ − s⁻ = mⱼ (sⱼ⁺ − sⱼ⁻) / M
x = (s₀ − s⁻) / (s⁺ − s⁻)
fⱼ = (1 − x) fⱼ⁻ + x fⱼ⁺
```

Here x is the mass share of the upper equilibrium within j, and fⱼ is the
liquid mass fraction within j. The [single transition in Nicholls et al.,
§2.1.1, equation 1](credits.md#initial-thermal-state) gives the same fraction
for pure solid and liquid endpoints. For an upper endpoint that still contains
periclase, fⱼ⁺ is less than one. Across two solids fⱼ can stay zero.
Weight the complete endpoint inventories by x once. Equal Gibbs potentials
give ΔH = T ΔS, hence ΔU = T ΔS − p ΔV. The endpoints already contain this
internal energy difference. Adding another latent heat would violate the balance.

Several positive simultaneous jumps give one equation for several independent
shares. Only the two extremes fix them all. An interior target, or an endpoint
pair with indistinguishable entropy on the target, returns `ambiguousState`
with component keys. A decreasing entropy jump fails the stability check.

## Search and resolution

[The inversion](../@simulation/src/isentropic/fn/Isentropic.cpp) uses S04's
mass binding, common occupied range, ordered branch boundaries, compensated
sums and phase reporting. Check both ends of each jump before searching a
continuous interval. Check entropy ordering at successive boundaries. A flat
interval at the target leaves temperature ambiguous. At a different target,
equal rounded totals can still describe a rising branch. Require that every
component have nondecreasing entropy between the two facing limits and that
at least one increase. Every bound mass is positive, so this implies a
strictly positive exact sum of the weighted changes. Reject decreasing totals.
Monotonicity between declared boundaries requires a stable law. The search cannot certify an
arbitrary supplied function between samples.

Use [bracketed linear interpolation](credits.md#equilibrium-of-condensed-mixtures)
and bisection every fourth trial, up to 224 trials including 56 forced halvings.
Every result requires a supported evaluation. An unlisted jump or unresolved
bracket fails. The [Fe exclusion](thermodynamics.md#component-contract) prevents
a solution inside a gap. No tolerance extends a pressure or temperature limit,
widens a jump, or substitutes the nearest endpoint for a missing state.

Recompute the entropy after selecting the phases. The [roundoff budget](../@simulation/src/isentropic/fn/EntropyResolution.hpp)
allows 16 binary64 epsilons for the products, compensated sums, division and
endpoint interpolation. On a continuous branch multiply by the larger absolute
specific entropy at its original ends. At a jump use the mass-weighted sum of
the larger absolute endpoint entropy of each component, before cancellation.
Only an in-range target can reach this check.

Changing the reference can put the target at zero. If the final bracket
consists of two adjacent binary64 temperatures, there is no representable
temperature between them. Only a supported sample strictly inside the original
branch can represent an interior target. With two such samples choose the
nearer entropy and allow at most half the measured entropy step. If one
temperature is a branch boundary, the only eligible sample is the interior
neighbour. Its residual can span up to one measured step. With no interior
sample the inversion fails. Exact boundary targets retain the separate
phase and ambiguity checks above.

In both cases cap the residual independently at 16 binary64 epsilons times
the higher bracket temperature times the original branch slope Δs/ΔT.
Use the facing one-sided entropies for that slope. This secant estimates
cₚ in J/(kg K) independently of a constant reference shift and bounds
acceptance even when the local entropy step is large. Re-evaluate the
chosen temperature and recompute its entropy. Return this computed entropy
only within both limits. A rejected evaluation still fails immediately,
including inside the Fe exclusion. The numerical budget supplies no
experimental uncertainty estimate.

## Reproducible checks

Run `mise run test-core --only isentropic --only iron --only mixture`, then
`.out/simulation/simulation-tests --only isentropic --verbose`.

- [The 1 kg control](../@simulation/test/isentropic/IsentropicTests.cpp) uses
  the [S04 test isobar](mixture.md#independent-checks) at 100 MPa and 1800 K.
  Set s₀ − s⁻ = 100000/1800 J/(kg K) against a jump of 400000/1800 J/(kg K).
  This gives 0.25 kg of liquid, 0.75 kg of solid and 312.5 cm³. Expansion by
  12.5 cm³ costs 1250 J, leaving ΔU = 98750 J. With pressure and temperature
  alone the split is ambiguous. The direct arithmetic budgets are 10⁻¹⁴ kg,
  10⁻¹² cm³ and 10⁻⁹ J, allowing a few binary64 operations and subtraction.
- Add 3 kg of inert solid at −100 J/(kg K) and −10 kJ/kg at 1800 K. For a test
  of both sides, choose fixed capacities of 1000 and 800 J/(kg K) for the
  melting and inert materials. Then s = 850 ln(T/1800) − 75 + x 100000/1800
  in J/(kg K). At the quarter jump the mixture occupies 612.5 cm³ with
  68750 J. Off the jump, the tolerance of 10⁻¹⁰ K covers the entropy budget
  divided by the minimum slope 850/2100 J/(kg K²) and logarithm rounding.
- [The Fe intersection test](../@simulation/test/isentropic/IronIntersections.cpp)
  bisects the direct component balances 48 times in 200 K intervals. The
  remaining span is about 10⁻¹² K including rounding. Allow 10⁻⁹ K, 10⁻¹⁶ m³
  and 10⁻⁶ J for the two numerical paths and the 1 kg shell at fixed pressure.
  Direct sums at identical T use 10⁻¹⁸ m³ and 10⁻⁸ J. Recovery from V and U
  uses the [S04 budgets](mixture.md#numerical-scope). Check each pressure
  at offsets −2, 0 and +2 Pa. Pure Fe inputs spanning the excluded temperatures
  must fail for entropy, enthalpy, shell queries and inventory recovery.
  Accept the exact supported edges and reject one binary64 step inward in
  temperature, entropy and enthalpy. Check the first pressure outside each
  exclusion too. The nearest Mg₂SiO₄ transitions at the three central
  pressures are 2403.596346, 2457.859901 and 3939.989803 K, respectively.
  The nearest approach in these checks exceeds 402 K. None of these
  silicate transitions lies in an Fe exclusion. A different component
  whose transition falls in such a gap would require a review of the
  shared range search before using that mixture.
- [The zero-reference control](../@simulation/test/isentropic/Resolution.cpp)
  subtracts each component's 0 Pa, 2400 K entropy from all of its phases.
  For 1 kg of the 30/70 mixture sweep 19.130 to 19.280 GPa in 1 MPa steps.
  At 19.157 GPa the entropy changes from −3.332 × 10⁻¹² to +1.410 × 10⁻¹²
  J/(kg K) across one binary64 temperature step near 2987.653469 K.
  Compare against the unshifted result with the same direct isentrope
  tolerances as the Fe intersection test. The additional 10⁻¹³ kg phase
  budget covers the change of melt partition over these temperature steps.
  A separate control moves each internal energy origin and its withdrawal
  bound by the same amount, setting U to zero at 19.157 GPa and 2987 K.
  Recover the temperature from entropy and the pressure and temperature
  from V and U at this state and at ±0.001 K, preserving both energy signs.
- [The liquidus controls](../@simulation/test/isentropic/Resolution.cpp)
  use 1 kg of the same 30/70 mixture. Set each component zero at 0 Pa and
  the chosen reference temperature. On macOS arm64, 2352 K at
  13152097900.123831 Pa requires the last temperature below the liquidus.
  The shifted residual magnitude is 4.206 × 10⁻¹² J/(kg K), below the step
  of 5.627 × 10⁻¹² and the secant cap of 7.034 × 10⁻¹². At 2353 K and
  13179826554.598827 Pa the first temperature above the liquidus gives
  4.070 × 10⁻¹², below the step of 5.912 × 10⁻¹² and cap of 4.963 × 10⁻¹².
  Check the branch side and forward entropy with both entropy origins.
  Only 2352 and 2353 K are automated here. For a manual negative control
  use 2351 K and 13124430443.113264 Pa. At target zero, the first
  interior temperature above 2745.0465201734082 K gives
  5.082156917524117 × 10⁻¹² J/(kg K), greater than the secant cap of
  4.961123131753894 × 10⁻¹². Return `numericalFailure` there. Rounding
  and the location of these last temperature steps can vary by platform.
- At 12139858802.812208 Pa and 95% Fe, two solid transitions near
  1084.964700703058 K are two binary64 temperatures apart on macOS arm64.
  Silicate entropy rises by 6.82 × 10⁻¹³ J/(kg K) between their facing limits.
  The rounded Fe entropy stays fixed. Both mixture entropies round to
  1095.8264406402784 J/(kg K). Reject that common target as ambiguous and
  check that 1050 and 2800 K are recovered from their own entropies.
- [Production probes](../@simulation/test/isentropic/Coverage.cpp) check
  the low-pressure vapor limits to 1 Pa, the common pressure ceiling and the
  160 GPa jump. Subtract the entire Fe entropy before solving for the silicate
  share independently. Check ΔU + p ΔV against T ΔS to 2 × 10⁻⁶ J for 1 kg,
  using the [silicate root and balance allowance](forsterite.md#verification-and-limits).
  Allow 10⁻¹¹ J/(kg K) for the entropy residual, above the 16-epsilon
  budget on these branches. With 30% Fe and a 2400 K reference, 1506 Pa fails
  and 1507 Pa succeeds. At a 2500 K reference the boundary lies between
  3126 and 3127 Pa. These are occupied mixture checks at the solved temperature.

At 160 GPa for 1 kg of the 30/70 mixture the 2400 K reference gives 5238.124472 K,
0.300000 kg liquid Fe and 0.363718 kg liquid silicate. The 2500 K reference
gives the same transition temperature and 0.503107 kg liquid silicate.
These values test the implementation on the [extended silicate model](forsterite.md#range-and-purpose).
High-pressure calorimetry, phase fractions and the mixed vapor pressure remain
unvalidated. A supported material query establishes no planetary pressure,
depth or mass interval. Those require the coupled hydrostatic solve.
