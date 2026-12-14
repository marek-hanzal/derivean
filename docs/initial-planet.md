# A dry, initially mixed planet

## What is prescribed

The [scenario parameters](../@simulation/src/initial-planet/schema/Parameters.hpp)
identify an already assembled, nonrotating body before the first simulation tick.
Its age and future integration time supply no mass or energy. A single homogeneous
mixture spans the entire enclosed mass coordinate q = m/M. Mechanical segregation
and reactions have not been simulated. Uniformly dispersed metal is a game assumption.

| Input | Default | Interpretation |
| --- | ---: | --- |
| Mass M | 5.0763445 × 10²⁴ kg | The [approved scenario](https://github.com/marek-hanzal/derivean/issues/471) uses 0.85 M⊕. |
| Fe mass fraction | 0.30 | Metal by mass. [Dou et al. (2024), §2.1](credits.md#surface-limits) use this fraction for a segregated core. |
| Mg₂SiO₄ mass fraction | 0.70 | Dry bulk silicate by mass from the same model composition. No core geometry or phase distribution is imported. |
| Potential temperature | 2,400 K at 0 Pa | Game choice from the two illustrative adiabats in [Nikolaou et al. (2019), Fig. 1](credits.md#surface-limits). Their Table 1 starts at 4,000 K with an atmosphere. |

M denotes the mass of the body being solved. M⊕ denotes the reference
5.97217 × 10²⁴ kg from [JPL, Earth, H](credits.md#planetary-astronomy-tidal-spin-evolution--insolation).
The quoted uncertainty of ±0.00028 × 10²⁴ kg applies to that present-day Earth
estimate alone. The scale factor 0.85 is a game choice. It leaves more
pressure margin than the 0.88 M⊕ comparison at the same composition and
potential temperature. The [original 1 M⊕ input](#coverage-of-the-original-earth-mass-input)
remains a rejection control. The solver never adjusts mass to fit a material law.

Fe and Mg₂SiO₄ are separately conserved. A kilogram of bulk Mg₂SiO₄ can occupy
several [silicate phases](forsterite.md). No additional elemental inventory is
added. The model omits nickel and other alloy constituents, iron oxide in silicate,
variable Mg/Si, aluminium and calcium oxides, volatiles and metal–silicate exchange.
The prescribed metal share cannot predict a future core mass or the elemental
abundances of a real planet. See [evidence and limits](initial-evidence.md).

## Preparing the radial input

[prepare](../@simulation/src/initial-planet/fn/InitialPlanet.cpp) takes the four
values and an explicit shell count. Keep the validated parameter tuple for identity,
including both fractions. Equality compares each value exactly. Keep numerical
resolution and code revision alongside it for replay. There is no random input.

S07 requires at least two shells to sample a radial temperature profile at
distinct enclosed masses. The [S06 pressure check](#checking-pressure-coverage-before-publication)
uses one midpoint per shell. The spherical prescription of the
[S07 equilibrium](initial-equilibrium.md) assigns one pressure to the
central tetrahedra and three per angular column in each subsequent shell.
The 3D solve can move the vertices and changes occupied pressures and
volumes at fixed component kilograms and specific entropy. The central
pressure check and free face have no occupied samples. Angular subdivision
resolves additional directions.
Reject fewer than two shells or a count beyond the [S06](hydrostatic.md)
address range as `invalidInput`.
Pass every accepted count through unchanged. This minimum applies only to the
year-zero scenario and gives no bound on spatial accuracy.

Require positive finite mass and absolute temperature and two fractions in [0, 1]
whose binary64 sum rounds to one. Multiply each fraction by M once to form the
inventory. These are the exact decimal products of the prescribed inputs.

| Input | M (kg) | Fe (kg) | Mg₂SiO₄ (kg) |
| --- | ---: | ---: | ---: |
| Approved default, 0.85 M⊕ | 5.0763445 × 10²⁴ | 1.52290335 × 10²⁴ | 3.55344115 × 10²⁴ |
| Original control, 1 M⊕ | 5.97217 × 10²⁴ | 1.791651 × 10²⁴ | 4.180519 × 10²⁴ |

For binary64 replay, evaluate `0.85 * 5.97217e24` before applying either
fraction. The resulting default inputs printed to 17 significant digits
are `1.5229033500000001e24` kg of Fe and `3.5534411499999997e24` kg of
Mg₂SiO₄. Do not initialize the components from the decimal table.

Reject loss of a positive component to underflow. Check the combined
mass to two binary64 epsilons relative to M. Rounding the fraction sum, both
weighted products together and their sum costs at most three half-epsilons to
first order for normal values. Neither amount is adjusted. S06 checks the shell
sums independently against the resulting component amounts.

Query [S04](thermodynamics.md) with those same kilograms, the two production
component laws, 0 Pa, the potential temperature and purpose `condensedReference`.
An unresolved transition returns the original ambiguity and component keys. No
phase fractions or extra energy are supplied. For the default input both
components are liquid. The [additive mixture](mixture.md) gives

```text
s₀ = (m_Fe s_Fe + m_silicate s_silicate) / (m_Fe + m_silicate)
   = 1,064.17958121637 J/(kg K)
```

This uses [Benjelloun, §4, equations 22–27](credits.md#equilibrium-of-condensed-mixtures)
for immiscible constituents at common pressure and temperature. Each of the
[Fe](iron.md) and [Mg₂SiO₄](forsterite.md) laws shares its energy and entropy
origins across its own phases, including transition offsets. A constant change in
one component's specific entropy shifts both sides of the isentropic condition
by the same mass-weighted amount at this fixed composition. A reset on just one
branch would change the phase split.

## First pressure trial

Use the condensed reference volume V₀ and density ρ₀ to start the existing
[hydrostatic iteration](hydrostatic.md#one-sweep). Integrating the
[Seager et al. (2007) mass and pressure equations](credits.md#hydrostatic-equilibrium)
at uniform density with zero exterior pressure gives

```text
R₀ = (3 V₀ / 4π)^(1/3)
p₀ = (2π/3) G ρ₀² R₀² = 3 G M² / (8π R₀⁴)
```

Use the [S06 shell integral](../@simulation/src/hydrostatic/fn/ShellMechanics.hpp)
from the center to R₀ with the [shared gravitational constant](credits.md#physical-constants-and-blackbody-color).
The default density is 3,160.485347 kg/m³ and p₀ is 73.6960760 GPa. These are
numerical starting conditions. Every shell is recomputed under its own pressure.

One layer ends at q = 1. With N shells, `uniformCubeRootMass` puts face i at
q = (i/N)³. The first pressure trial at the midpoint in mass is p₀ (1 − q^(2/3)).
For N = 4 it ranges from 14.9923980 to 70.7944748 GPa. Use the S06 material
checks' budget of 128 sweeps and relative tolerance 10⁻¹². The pressure and
half-shell balance tests and the independent mass checks must all pass.
The S07 solve uses the same prepared composition, entropy, mass partition,
pressure trial and radial numerical limits. It iterates over its own column
means and checks its own spherical virial residual. The S06 diagnostic
pressures never set a density, volume or energy on the selected 3D grid.

## Acceptance and lifetime

The layer supplies s₀ for every occupied material query. Its temperature field
records the potential temperature. At each local pressure the
[entropy inversion](../@simulation/src/isentropic/fn/Isentropic.hpp) must recover
the equilibrium temperature, phase amounts, volume and internal energy of the
whole mixture. The free face carries zero load. Every material point, including
the last interior sample, must satisfy the [occupied-volume limits](thermal-limits.md).
Reference volume and energy cannot be committed as a shortcut.

Successful preparation establishes only the inventory and reference. An invalid
reference, an unsupported interior state or failed hydrostatic checks prevent
publication. Report the failed trial separately from any converged profile.
Preserve the component quantities through [3D conversion](initial-equilibrium.md)
and [verification](motion-start.md). Record the internal joules of the stored
matter and the gravitational energy of its actual 3D geometry separately.
The radius and both energies follow from this construction at the prescribed
mass, composition and entropy. There is no physical time interval or external
work between two different discretizations of these initial data.

[Initial redistribution](seeded-graph.md) keeps each point's mass and geometry,
both constituent totals and the total internal energy. Pressure, temperature
and phase amounts respond to the new local mixture. No entropy field, imposed
temperature profile or second accretion energy accompanies the material into
later evolution.

## Coverage of the original Earth-mass input

Run [prepare](../@simulation/src/initial-planet/fn/InitialPlanet.hpp) with
`{5.97217e24, 0.30, 0.70, 2400}` and four shells. Pass the result through
[initializeRadial and iterateRadial](../@simulation/src/hydrostatic/fn/Radial.hpp).
For this control p₀ is 82.1293553 GPa. The first midpoint trials span
16.7080263 to 78.8957146 GPa. The [silicate model](forsterite.md#range-and-purpose)
reaches 170 GPa. At that limit the mixture at s₀ gives 5,477.617 K. The
next representable pressure above the limit returns `unsupportedState`.

The fourth sweep evaluates the first shell at 169.985091 GPa and 5,477.259 K.
Its integrated weight gives a central pressure pᶜ = 179.818122 GPa and first
outer face pressure pᶠ = 166.829736 GPa. The fifth sweep requests 171.635952 GPa
at q = 1/128. S04 rejects that input. There is no temperature at this trial
pressure and no equilibrium to publish. With eight and sixteen shells the first
rejected midpoint pressures are 173.204179 and 175.697255 GPa respectively.

The rejected shell spans q from 0 to 1/64 at four shells and contains
9.331515625 × 10²² kg. Within that first uniform-density shell, the pressure drop
from the center scales as r² and the enclosed mass as r³, by the same S06
equations. The fourth sweep therefore places a fraction
`q = ((pᶜ − 170 GPa)/(pᶜ − pᶠ))^(3/2) / 64` above the limit, about
6.133 × 10²² kg. This estimates the affected mass in that trial alone.
The approved default starts from its own smaller inventory. A failed
Earth-mass run cannot retry with the default or a coarser grid.

## Coverage depends on the selected radial grid

For a diagnostic, repeat the same radial calculation with
`{0.90 * 5.97217e24, 0.31, 0.69, 2400}`. Change only the shell count. Each run
solves on the requested grid. The S06 result below describes only the occupied samples
and interior faces of that grid. The iteration tolerance bounds the discrete balance
residuals. It gives no guarantee that a finer grid or the continuous profile
remains inside the material domain.

| Shells | S06 solve alone | Pressure checked |
| ---: | --- | --- |
| 4 | Converged | 165.660349 GPa at the center |
| 8 | Converged | 169.066883 GPa at the center |
| 16 | Rejected | 170.297806 GPa at the center, despite 169.817203 GPa at the first midpoint |
| 32 | Rejected | 170.325985 GPa at the first midpoint, q = 1/65536, on sweep 6 |

Neither rejected run returns an equilibrium. The 170 GPa silicate ceiling applies
at every resolution. Report the chosen shell count with each outcome.
The failed refinements rule out claiming resolution-independent coverage for
this composition. A failed run cannot fall back to a coarser successful one.

## Checking pressure coverage before publication

[verifyCoverage](../@simulation/src/initial-planet/fn/VerifyCoverage.cpp)
receives the converged S06 midpoint solution on the selected N shells and the
exact parameters used to prepare it. Compare like radial discretizations at
every doubling. This diagnostic precedes construction of the S07 tetrahedra.
It can veto publication. It cannot certify the column means or supply their
state. After the S07 solve, `verifyProfileCoverage` separately checks the
returned reference mass, number of shells, pressure ordering from the
center through every interface to the vacuum and the actual S04 states
at the inner faces and half-mass pressures on the prescribed isentrope.
Each reported half-mass temperature must match the forward calculation.
Only the [recovery from the final S01 points](motion-start.md) checks the
actual occupied states after the vertices move. Any failure leaves the
previous revision intact.

Prepare the same component kilograms, entropy, spacing and solver controls once
for the diagnostic. Double the shell count and call the existing
[solveRadial](../@simulation/src/hydrostatic/fn/Radial.cpp) from its usual first
trial. Each check starts independently. Keep only the central pressure for
comparison. There is no second 3D mesh, transfer between grids, extra heat,
interpolation into the selected solution or new hydrostatic solver.

### Conditional estimate

At fixed composition the central pressure is the maximum by hydrostatic
balance. Let L be the smallest [S04 pressure ceiling](thermodynamics.md) of
the positive-mass components. S04 still checks all its other restrictions,
including local temperature, coexistence and low-pressure conditions, on every
solve. Before accepting each isentropic solve, [S06 checks the inner
face](../@simulation/src/hydrostatic/fn/ShellMaterial.cpp) of every shell,
including q = 0 at the integrated central pressure. For successive central
pressures in Pa at K, 2K and 4K shells, let A(K) = relativeTolerance × p(K).
Either of the following two criteria suffices (logical OR).

```text
d₁ = |p(2K) − p(K)|
d₂ = |p(4K) − p(2K)|
contraction     = d₂ ≤ d₁ / 2 AND L − p(4K) > d₂ + A(4K)
iteration scale = d₁ ≤ A(2K) AND d₂ ≤ A(4K) AND L − p(4K) > 2 A(4K)
```

The contraction criterion asks for at least first-order decay of the observed
pressure changes under doubling. If the same contraction continues, the sum
of all further absolute changes is at most d₂(1/2 + 1/4 + …) = d₂. Use the
latest change as a conditional allowance for remaining spatial error. Reserve
one additional S06 relative tolerance at the latest pressure to avoid accepting
a margin at the iteration scale. This last term is a numerical precaution.
The fixed-point residual does not bound the true pressure error without a
conditioning estimate.

The geometric sum uses absolute changes, so a change of sign by itself
does not invalidate the estimate. At the iteration scale, adjacent binary64
pressures can alternate indefinitely without halving their difference.
Only the iteration-scale criterion requires the double margin 2 A(4K).
It reserves a full allowance for unresolved spatial changes and another
for the iteration, even if the last difference is zero. It assumes further
spatial drift stays within that first allowance. Two small changes alone
cannot prove this.

Start with K = N. If neither test passes, double K and reuse the last
two pressures. Stop after at most six doublings from N. This explicit work
budget permits 2 through 128 shells from the smallest admissible input.
The usual first comparison costs 6N diagnostic shells. The maximum is 126N
in total on grids up to 64N, each with the ordinary 128-sweep cap.
Check the S06 address limit before multiplying. Never lower N or relax a
tolerance to fit the budget.

A material rejection reports the selected and diagnostic counts, failed
sweep, q interval, trial pressure, available temperature and underlying S04
reason. If the numerical budget runs out, report the last central state,
changes and remaining margin as `inconclusive`. Both outcomes block publication.
An inconclusive calculation supplies no evidence that the physical limit
was crossed.

Changing phase boundaries, irregular convergence and accidental cancellation
can break the assumed contraction at later refinements. This check cannot
prove continuous coverage or determine the accuracy of the selected radius,
melt fractions, surface state or energy. Keep the [independent pressure
integration](../@simulation/test/initial-reference/Profile.cpp), material
comparisons and [3D verification](initial-graph.md) separate.

### Low pressure inside the surface shell

The central pressure check cannot resolve the low-pressure band next to
vacuum. As a separate diagnostic at `e2fb0fb0`, call [initializePlanet](../@engine/src/initial-planet/fn/InitializePlanet.hpp)
with `{2e17, 0, 1, 3000}`, four shells, one surface refinement, zero empty
margin and force limit 1/6. This 2 × 10¹⁷ kg body of pure Mg₂SiO₄ is a
resolution test. Its outer midpoint at q = 0.7109375 passes at 125,887 Pa
and 3,000.006 K. The eight- and sixteen-shell radial checks pass and the
graph publishes the 800 selected volumes.

Requesting 32 shells puts the outer midpoint at q = 0.9545745849609375.
On the first sweep, 18,884 Pa allows at most 2,969.384 K under the
[silicate vapor screen](forsterite.md#range-and-purpose). The prescribed
entropy exceeds that endpoint. S04 rejects the trial before publication
and the previous sample remains intact.

Bisect the same isentrope between 10.4 and 100,000 Pa to locate the lower
pressure limit near 23,261.16 Pa. The four-shell mean density is 2,484 kg/m³.
With d = 2,000 kg/m³ and `p* = 23,262 Pa` the [spherical bound](thermal-limits.md#how-much-material-could-the-surface-approximation-affect)
gives at most 1.567 × 10¹⁶ kg in that pressure band. The rejected 32-shell
trial reports the entire outer shell, 1.817 × 10¹⁶ kg. Neither quantity
measures vapor loss.

### Pressure margin of the approved initial state

At revision `be625505`, call `prepare({}, 4)`, `solveRadial` and `verifyCoverage`.
For the comparison, set only `massKilograms = 0.88 * 5.97217e24` and repeat.
The 800-point grid at that revision had four shells and one surface
refinement. The two diagnostic runs solve only the S06 radial problem.
Both rows below use 30/70 and 2,400 K. All pressures are in GPa. The last column subtracts the last absolute change and the iteration
allowance from the distance to the 170 GPa silicate ceiling.

| Mass | Selected p(4) | Check p(8) | Check p(16) | L − p(16) | Conditional margin |
| --- | ---: | ---: | ---: | ---: | ---: |
| Default, 0.85 M⊕ | 155.523100 | 158.577571 | 159.732541 | 10.267459 | 9.112489 |
| Comparison, 0.88 M⊕ | 160.474214 | 163.690708 | 164.876847 | 5.123153 | 3.937014 |

For the default the changes are 3.054471 and 1.154970 GPa. Their ratio
is 0.378124. The iteration allowance at 16 shells is 0.160 Pa. The remaining
margin depends on the [contraction assumption](#conditional-estimate) and
applies only to this initial pressure check. It cannot guarantee coverage
during later compression, segregation or heating. Future states must satisfy
the material laws at their own local composition, pressure and temperature.

### Reproducing the coverage checks

For each case call `prepare`, then `solveRadial` on the selected input. Pass
only a successful S06 result to `verifyCoverage` with the same parameters.
The following pressures describe that diagnostic. For S07 also pass the
prepared input and `Solution.radial` to `verifyProfileCoverage`.
The [S07 comparison](motion-start.md) distinguishes its pressure readings
from the actual pressures in the occupied volumes.

- With 1 M⊕, 30/70, 2,500 K and N = 2, S06 gives
  169.909054 GPa at the center. The four-shell diagnostic fails at q = 1/128
  and 170.309796 GPa. Publication stops.
- With 0.90 M⊕, 31/69 and 2,400 K, N = 2, 4 and 8 all reach the rejected
  16-shell check above. From N = 2 the change from four to eight shells is
  3.406534 GPa, larger than the remaining 0.933117 GPa.
- With 0.90745308 M⊕, 30/70, 2,400 K and N = 2, the last change at 128 shells
  is 20.294 MPa against 6.752 MPa of margin. Report insufficient resolution
  at 169.993248 GPa and 5,477.455 K. No material failure was observed.
- For 159 kg of pure Fe at 500 K and N = 2, the central pressure is
  0.0002448246409426357 Pa. On macOS arm64 the first change is zero and
  the next is one binary64 step, 5.421 × 10⁻²⁰ Pa. Both fit the
  2.448 × 10⁻¹⁶ Pa iteration allowance. The radial check passes at eight
  shells. This tests numerical resolution only. The separate 3D pressure
  check rejects this small body before publication.

At revision `761cc494`, multiply M⊕ separately by 0.85 and 0.88. For each
factor, check the [four variants](../@simulation/test/initial-planet/ControlInputs.hpp)
at N = 2, 4, 8 and 16. All 32 checks passed. The selected shell inventories,
temperatures and energies remained identical. On macOS arm64, release, one
timed call per variant at N = 4 took 42.8–46.3 ms for the diagnostic alone.

As a separate sensitivity check, use 30/70 at 2,400 and 2,500 K and 31/69
at 2,400 K. For each, use the test integration `fromCenter` at 170 GPa and
resolution 512. Divide its surface mass by M⊕. Perturb this ratio by ±0.0001
and multiply by M⊕ for two nearby inputs. This perturbation exceeds the largest
change in ratio from integration resolution 256 to 512 (1.31 × 10⁻⁸).
For every integer N from 2 through 8 all 21 lower cases passed and all 21
higher cases encountered an unsupported trial. The longest single check took
551 ms. Peak process memory for this 42-case study was 3.71 MB. The integration
and the checks share material laws. These results test numerical discrimination
near their pressure ceiling and supply no new experimental calibration.
