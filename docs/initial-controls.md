# Year-zero radial controls

## Reproduction

Run these commands from the repository root. The [core tests](../@simulation/test/initial-planet/InventoryTests.cpp)
check the input table, the two condensed component entropies, invalid inputs and the phase probe.
The [integration tests](../@simulation/test/initial-planet/InitialPlanetTests.cpp) use the production
[scenario](initial-planet.md), S06 and both S04 recovery paths. The detailed output includes SI quantities at every occupied sample.

```sh
mise run test-core --only initialPlanet --only isentropic
mise run test-integration --only initialPlanet --only initialCoverage
.out/simulation/simulation-tests --only initialPlanet --verbose
.out/simulation/simulation-tests --only initialCoverage --verbose
```

All calculations use zero elapsed time, no seed, one constant composition per body,
N shells with boundaries qᵢ = (i/N)³, 128 sweeps at most and 10⁻¹² relative pressure and balance tolerances.
For the longer independent pressure integration run
`mise run test-integration --only initialReference` explicitly. Its [comparisons](../@simulation/test/initial-reference/Compare.cpp)
check both phase partitions and account for gaps in S04. The [3D calculations](initial-graph.md)
use their own explicitly identified mass controls. The comparisons here end before projection.

## Failure at the original mass

Let M = 5.97217 × 10²⁴ kg. At 30/70, 2,400 K the input contains 1.791651 × 10²⁴ kg Fe and
4.180519 × 10²⁴ kg Mg₂SiO₄. At 31/69 the transfer is 5.97217 × 10²² kg.
The [original profile](initial-planet.md#coverage-of-the-original-earth-mass-input)
exceeds the [silicate model's 170 GPa limit](forsterite.md#range-and-purpose).
Changing composition or temperature alone also fails. Each entry below gives the **first rejected trial pressure**
at the midpoint of the innermost shell in GPa. That shell spans 0 ≤ q ≤ 1/N³.
Its temperature at the rejected pressure, the converged central pressure and an equilibrium energy are unavailable.
A second call must repeat the failure.

| N | Shell mass (kg) | 30/70, 2,400 K | 31/69, 2,400 K | 30/70, 2,500 K |
| ---: | ---: | ---: | ---: | ---: |
| 4 | 9.331516 × 10²² | 171.635952 | 171.962212 | 170.309796 |
| 8 | 1.166439 × 10²² | 173.204179 | 175.156699 | 171.681563 |
| 16 | 1.458049 × 10²¹ | 175.697255 | 177.687275 | 174.121060 |

At N = 4 the preceding pressure sweep puts about 6.133 × 10²² kg, 6.442 × 10²² kg
and 4.937 × 10²² kg respectively above the limit.
Each estimate applies only to its corresponding rejected trial. The [first-shell pressure drop](hydrostatic.md#one-sweep)
is proportional to r². If the crossing falls inside that shell, multiply its mass by
[(pᶜ − 170 GPa)/(pᶜ − pᶠ)]^(3/2), using central and outer face pressures from the same sweep.

A single shell concealed the problem on `f4a65172`. Calling `prepare({}, 1)` succeeded,
then `solveRadial` gave 156.772152 GPa with a single material temperature.
Since `511d4574` S07 rejects this input during preparation. The minimum of two shells is a
representability condition. At 2,500 K and mass M, N = 2 gives 169.909054 GPa whereas
N = 3 rejects 175.913524 GPa at the center. For this comparison use the +100 K parameters
in `variants(original)`, prepare each resolution separately and call `solveRadial`.
A covered coarse calculation cannot establish coverage of the refined profile.
The [silicate continuation above 136 GPa](forsterite.md#range-and-purpose) is a model assumption
even at points inside the 170 GPa limit. Convergence of the pressure sweeps cannot validate this continuation.

## Radial convergence and permission to publish

The [coverage tests](../@simulation/test/initial-planet/CoverageTests.cpp) first require a converged
S06 solution on the selected N shells. All nine central pressures below meet the 170 GPa limit on
that grid. The [S07 coverage check](../@simulation/src/initial-planet/fn/VerifyCoverage.hpp) then
decides whether refinement leaves enough evidence to use the selected solution.
A rejection stops publication. Passing this check still requires the separate [3D checks](initial-graph.md).
Only the selected solution can supply the 3D state. The tests compare the component inventories,
geometry, pressure, temperature, energy, totals and diagnostics before and after the call for exact equality.

| Mass | Fe / silicate | Potential T (K) | N | Selected center (GPa) | S07 coverage | Median check (ms) |
| --- | --- | ---: | ---: | ---: | --- | ---: |
| M | 30/70 | 2500 | 2 | 169.909054 | Reject | 0.648 |
| 0.90 M | 31/69 | 2400 | 4 | 165.660349 | Reject | 19.760 |
| 0.90 M | 31/69 | 2400 | 8 | 169.066883 | Reject | 9.187 |
| 0.85 M | 30/70 | 2400 | 4 | 155.523100 | Pass | 47.485 |
| 0.85 M | 31/69 | 2400 | 4 | 157.307101 | Pass | 46.881 |
| 0.85 M | 30/70 | 2500 | 4 | 154.107482 | Pass | 50.302 |
| 0.88 M | 30/70 | 2400 | 4 | 160.474214 | Pass | 46.648 |
| 0.88 M | 31/69 | 2400 | 4 | 162.320434 | Pass | 46.910 |
| 0.88 M | 30/70 | 2500 | 4 | 158.935229 | Pass | 49.259 |

At M and 2,500 K the four-shell diagnostic fails at the first midpoint, 170.309796 GPa.
For both 0.90 M selections the 16-shell diagnostic fails at the center, 170.297806 GPa.
The lower masses are test inputs only. The tables below retain S06 measurements even where S07 withholds publication.

On `0b76e7c8` five serial runs of `/usr/bin/time -l .out/simulation/simulation-tests --only initialCoverage --verbose`
on the machine below gave 27 checks, median wall time 0.37 s and median peak resident size 2,916,352 bytes.
The last column times `verifyCoverage` alone. This bounded test can miss errors beyond the sampled refinements.

## Sensitivity of the lower-mass control

The specified −10% mass variant is a **test control**. It leaves the original default in place.
To exercise the full calculation around a supported input, start a separate comparison at
M′ = 0.90 M = 5.374953 × 10²⁴ kg, 30/70 and 2,400 K.
Change only the ratio to 31/69, only the potential temperature to 2,500 K, or only the mass to 0.90 M′.
The mass columns below are in 10²⁴ kg. The specific entropy at 0 Pa is in J/(kg K).

| Case | Fe | Mg₂SiO₄ | s₀ |
| --- | ---: | ---: | ---: |
| Control | 1.61248590 | 3.76246710 | 1064.179581 |
| 31/69 | 1.66623543 | 3.70871757 | 1078.063199 |
| +100 K | 1.61248590 | 3.76246710 | 1127.598455 |
| −10% | 1.45123731 | 3.38622039 | 1064.179581 |

The shell sums give the internal energy U on the [S04 component references](initial-planet.md#preparing-the-radial-input).
Ω is the [spherical binding energy](hydrostatic.md#one-sweep). The later S05 field uses the actual occupied geometry.
The silicate column uses only the silicate mass as denominator. Fe was entirely liquid at the sampled states.
The last column reports the maximum absolute difference between entropy recovered from volume and energy and s₀.

| Case | N | V (10²¹ m³) | R (km) | Central p (GPa) | U (10³¹ J) | Ω (10³² J) | Liquid silicate (%) | Max Δs (J/kg/K) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Control | 4 | 1.09560267 | 6395.2102 | 163.772630 | 1.9729676 | -1.8534971 | 86.50298 | 1e-11 |
| 31/69 | 4 | 1.08624320 | 6376.9472 | 165.660349 | 1.9802689 | -1.8587459 | 86.37785 | 1.1e-10 |
| +100 K | 4 | 1.10433102 | 6412.1482 | 162.205605 | 2.0591050 | -1.8491301 | 89.78848 | 6.14e-12 |
| −10% | 4 | 1.00445610 | 6212.7057 | 148.914738 | 1.6814149 | -1.5457160 | 87.59556 | 2.96e-12 |
| Control | 8 | 1.11272738 | 6428.3580 | 167.107177 | 2.0039560 | -1.8632286 | 87.48506 | 1.94e-10 |
| 31/69 | 8 | 1.10330022 | 6410.1525 | 169.066883 | 2.0114728 | -1.8685053 | 87.25869 | 1.65e-10 |
| +100 K | 8 | 1.12107730 | 6444.3974 | 165.430332 | 2.0903196 | -1.8589553 | 90.46423 | 7.91e-11 |
| −10% | 8 | 1.01826507 | 6241.0464 | 151.868887 | 1.7100307 | -1.5540885 | 88.91400 | 1.16e-10 |
| Control | 16 | 1.11349594 | 6429.8377 | 168.322816 | 2.0283389 | -1.8677974 | 86.57059 | 2.33e-10 |
| +100 K | 16 | 1.12177215 | 6445.7286 | 166.593984 | 2.1145155 | -1.8634756 | 89.71841 | 2.36e-10 |
| −10% | 16 | 1.01770406 | 6239.9000 | 152.920198 | 1.7308987 | -1.5578534 | 87.84912 | 7.03e-11 |

At N = 4 adding metal transfers 5.374953 × 10²² kg, decreases radius by 18.263 km
and raises central pressure by 1.888 GPa. The signed change in U under a composition change depends on
the component energy origins. Heating increases radius by 16.938 km and the liquid share of the silicate
by 3.2855 percentage points. Removing a tenth of M′ reduces radius by 182.504 km and central pressure by 14.858 GPa.
The signs concern these laws and inputs. There is no prescribed target radius or melt percentage.

**The [31/69 case fails at N = 16](initial-planet.md#coverage-depends-on-the-selected-radial-grid).** Every midpoint is covered, then the center reaches 170.297806 GPa.
The affected shell contains 1.312244 × 10²¹ kg and its pressure integral places about 3.200408 × 10²⁰ kg
above 170 GPa. The tests require rejection there even though both coarser runs succeeded.
The changes with N illustrate the effect of spatial sampling. In particular a small change in radius can
coexist with a larger change in the mass of melt. Use an independent integration for spatial error estimates.

## Profile at four shells

Each pair in the final columns gives mass fraction / volume fraction of the **whole sample**.
Solid Fe has zero of each here. The solid and liquid silicate contributions together retain the full
Mg₂SiO₄ inventory, including the [incongruent-melting approximation](forsterite.md#incongruent-melting).
The four interior rows per case come from the stored shell kilograms, m³ and joules alone.
At q = 0 evaluate S04 at the computed central pressure and s₀. At q = 1 show the **condensed reference**
at 0 Pa. Neither endpoint adds mass. The outer occupied sample is at q = 0.7109375.

| Case | q | p (GPa) | T (K) | ρ (kg/m³) | u (MJ/kg) | s (J/kg/K) | Fe liquid m / V | Silicate solid m / V | Silicate liquid m / V |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Control | 0.0 | 163.77263 | 5328.250 | 6272.547 | 7.404456 | 1064.179581 | 0.30000 / 0.16898 | 0.37169 / 0.43206 | 0.32831 / 0.39896 |
| Control | 0.0078125 | 156.38345 | 5152.104 | 6191.714 | 7.071312 | 1064.179581 | 0.30000 / 0.16833 | 0.30133 / 0.35079 | 0.39867 / 0.48087 |
| Control | 0.0703125 | 132.37122 | 4698.254 | 5953.583 | 6.134970 | 1064.179581 | 0.30000 / 0.16747 | 0.13104 / 0.15784 | 0.56896 / 0.67469 |
| Control | 0.2734375 | 88.40654 | 4225.550 | 5536.780 | 4.759656 | 1064.179581 | 0.30000 / 0.16953 | 0.12473 / 0.15198 | 0.57527 / 0.67848 |
| Control | 0.7109375 | 28.68222 | 3241.179 | 4470.454 | 2.553332 | 1064.179581 | 0.30000 / 0.16541 | 0.06644 / 0.07840 | 0.63356 / 0.75619 |
| Control | 1.0 | 0.00000 | 2400.000 | 3160.485 | 1.585639 | 1064.179581 | 0.30000 / 0.14415 | 0.00000 / 0.00000 | 0.70000 / 0.85585 |
| 31/69 | 0.0 | 165.66035 | 5373.463 | 6333.675 | 7.458730 | 1078.063199 | 0.31000 / 0.17591 | 0.38562 / 0.45113 | 0.30438 / 0.37295 |
| 31/69 | 0.0078125 | 158.17649 | 5194.700 | 6251.123 | 7.121155 | 1078.063199 | 0.31000 / 0.17522 | 0.31588 / 0.36980 | 0.37412 / 0.45498 |
| 31/69 | 0.0703125 | 133.87313 | 4712.259 | 6003.879 | 6.155969 | 1078.063199 | 0.31000 / 0.17408 | 0.12926 / 0.15664 | 0.56074 / 0.66929 |
| 31/69 | 0.2734375 | 89.40783 | 4237.796 | 5582.570 | 4.773148 | 1078.063199 | 0.31000 / 0.17624 | 0.12322 / 0.15104 | 0.56678 / 0.67272 |
| 31/69 | 0.7109375 | 29.01102 | 3249.419 | 4509.637 | 2.564581 | 1078.063199 | 0.31000 / 0.17216 | 0.06632 / 0.07883 | 0.62368 / 0.74900 |
| 31/69 | 1.0 | 0.00000 | 2400.000 | 3184.116 | 1.591094 | 1078.063199 | 0.31000 / 0.15007 | 0.00000 / 0.00000 | 0.69000 / 0.84993 |
| +100 K | 0.0 | 162.20561 | 5290.773 | 6196.625 | 7.422813 | 1127.598455 | 0.30000 / 0.16725 | 0.21863 / 0.25420 | 0.48137 / 0.57855 |
| +100 K | 0.0078125 | 154.93164 | 5117.699 | 6119.162 | 7.098892 | 1127.598455 | 0.30000 / 0.16667 | 0.14549 / 0.17159 | 0.55451 / 0.66174 |
| +100 K | 0.0703125 | 131.20161 | 4848.583 | 5922.175 | 6.320298 | 1127.598455 | 0.30000 / 0.16734 | 0.11169 / 0.13432 | 0.58831 / 0.69834 |
| +100 K | 0.2734375 | 87.59593 | 4361.533 | 5503.512 | 4.935870 | 1127.598455 | 0.30000 / 0.16936 | 0.10556 / 0.12836 | 0.59444 / 0.70228 |
| +100 K | 0.7109375 | 28.38900 | 3342.742 | 4430.289 | 2.704238 | 1127.598455 | 0.30000 / 0.16499 | 0.04437 / 0.05211 | 0.65563 / 0.78290 |
| +100 K | 1.0 | 0.00000 | 2500.000 | 3135.411 | 1.741003 | 1127.598455 | 0.30000 / 0.14517 | 0.00000 / 0.00000 | 0.70000 / 0.85483 |
| −10% | 0.0 | 148.91474 | 4976.061 | 6110.666 | 6.744341 | 1064.179581 | 0.30000 / 0.16774 | 0.22612 / 0.26491 | 0.47388 / 0.56736 |
| −10% | 0.0078125 | 142.25191 | 4821.476 | 6039.296 | 6.462805 | 1064.179581 | 0.30000 / 0.16726 | 0.15587 / 0.18548 | 0.54413 / 0.64726 |
| −10% | 0.0703125 | 120.49884 | 4581.788 | 5852.403 | 5.768098 | 1064.179581 | 0.30000 / 0.16803 | 0.13022 / 0.15735 | 0.56978 / 0.67462 |
| −10% | 0.2734375 | 80.48106 | 4125.504 | 5445.059 | 4.502972 | 1064.179581 | 0.30000 / 0.16985 | 0.12220 / 0.14915 | 0.57780 / 0.68100 |
| −10% | 0.7109375 | 26.09110 | 3177.556 | 4384.941 | 2.433966 | 1064.179581 | 0.30000 / 0.16427 | 0.05859 / 0.06858 | 0.64141 / 0.76716 |
| −10% | 1.0 | 0.00000 | 2400.000 | 3160.485 | 1.585639 | 1064.179581 | 0.30000 / 0.14415 | 0.00000 / 0.00000 | 0.70000 / 0.85585 |

## Low-pressure coverage

The [surface check](../@simulation/test/initial-planet/Surface.hpp) locates the local S04 coverage boundary
along the same isentrope. At 2,400 and 2,500 K, [NIST-JANAF Fe-008](credits.md#surface-limits)
gives log₁₀ Kf of −1.822 and −1.505 at 0.1 MPa. Start within ±1 Pa of Kf × 100,000 Pa,
where Kf is the dimensionless formation constant. Require an unsupported lower endpoint and a supported
upper endpoint. Bisect this 2 Pa interval 16 times to resolve about 0.000031 Pa numerically.
There is no comparable physical accuracy for a mixture. The Fe vapor screen assumes unit activity and ideal vapor.
The [silicate screen](forsterite.md#range-and-purpose) and both temperature envelopes remain active.

For the solved spherical radius R and body mass B, the [hydrostatic mass bound](thermal-limits.md#how-much-material-could-the-surface-approximation-affect)
uses x = 8πR⁴p/(G B²) and gives an upper mass B x/(1 + √(1 − x)) below pressure p.
Use the admitted endpoint and repeat at 100 kPa for sensitivity. Check mean density ≥ 2,000 kg/m³
as assumed in the earlier bound. The ceilings below round upward and refer to N = 4.

| Case | Cutoff bracket (Pa) | Band ceiling (kg) | 100 kPa ceiling (kg) | Last shell (kg) |
| --- | ---: | ---: | ---: | ---: |
| Control | 1506.607707–1506.607738 | 8.828e16 | 5.860e18 | 3.1074e+24 |
| 31/69 | 1506.607707–1506.607738 | 8.728e16 | 5.793e18 | 3.1074e+24 |
| +100 K | 3126.082144–3126.082175 | 1.852e17 | 5.922e18 | 3.1074e+24 |
| −10% | 1506.607707–1506.607738 | 8.736e16 | 5.799e18 | 2.7967e+24 |

These are conditional mass ceilings for pressure bands inside the spherical discretization.
The finite outer shells retain all their assigned material. No gas mass, loss rate or stability of exposed melt
in vacuum follows from the estimate. The [thermal limits](thermal-limits.md) and
[material evidence](initial-evidence.md) describe the separate uncertainties and absent measurements.

## What the tests distinguish

- At 0 Pa compute each stable component entropy separately and weight by the prescribed mass fractions.
  Exact silicate coexistence at 2,163 K without an extra constraint must fail. The next binary64 temperature
  above 2,500 K is outside the Fe reference envelope. Invalid fractions, zero mass, underflow, nonfinite
  parameters, fewer than two shells and unaddressable shell counts must also fail. Both the radial initializer
  and the material query reject nonfinite entropy and attempts to combine entropy with energy or a liquid fraction.
- For the original 30/70 composition at 84 GPa the 2,400 K potential temperature gives 4,170.642 K locally.
  Apply the phase probe to the original request, leaving its reference temperature intact.
  At 84 and 84.001 GPa the result must be unchanged. The S04 branch set differs at 100 kPa, and 0 Pa
  is unavailable for occupied matter. On `a8f50cfe` both nearby probes incorrectly returned an alternative.
  After `ea981a8d` both pass.
- At each shell use the [energy constraint](mixture.md) at the returned pressure and temperature to select
  any coexistence split. Separately recover the same state from the two masses, volume and U.
  Check component keys and both phase contributions. Repeat the radial preparation and solution from scratch
  and require exact replay of all shell fields for the control at N = 4 and N = 8.
- At fixed composition, [Benjelloun §4, equations 22–27](credits.md#equilibrium-of-condensed-mixtures)
  gives du = T ds − p dv, so h = u + pv obeys dh = v dp on the isentrope.
  Positive isentropic compressibility makes v nonincreasing with pressure. Between each pair of successive
  midpoints require Δh/Δp to lie between their specific volumes in m³/kg. This checks the sign and size
  of compression work without differentiating a phase boundary or inventing a latent heat term.
- For binary64 products and the rounded inventory table allow 5 × 10⁻¹⁶ relative.
  For individual shell amounts and body mass sums allow 10⁻¹⁵ of their corresponding total mass,
  twice that for subtracting two component inventories. Direct volume, energy and radius calculations
  allow 10⁻¹⁴ relative for up to 16 terms, products and a cube root.
  For phase mass closure, density and the direct reference entropy allow 10⁻¹⁵ relative.
- Keep the [S04 recovery budgets](mixture.md#numerical-scope) of 0.05 Pa and 10⁻⁶ K.
  As in [projection verification](../@simulation/src/hydrostatic-graph/fn/VerifyProjection.cpp), allow
  10⁻¹⁰ of the corresponding component mass and volume for each phase, and 10⁻⁹ J/(kg K)
  absolute entropy error through recovery. These are numerical checks. Uncertainties in the initial
  parameters and the Fe and silicate constitutive laws remain separate.

## Reproduction cost

On `0b76e7c8` the registered `initialPlanet` suite passed 50 core and 2,437 integration checks.
The `isentropic` suite passed 383 core checks. The separate `initialReference` study passed 15,998 checks
in 7.64 s including incremental build. The standard CPU run took 3.87 s for 24,282 checks including
the other registered suites and excluding explicit studies. All 154 measurement and rejection rows
of `initialPlanet` reproduced the earlier run below, excluding elapsed time.

On `3febcc43`, Apple M3 Max, macOS arm64, Apple Clang 21 release, five serial runs of
`/usr/bin/time -l .out/simulation/simulation-tests --only initialPlanet --verbose`
returned identical sample rows, boundary checks and global results. Median wall time for the
process was 0.29 s with a median peak resident size of 3,244,032 bytes. This includes the test
runner, recovery and replay. The median wall times below in milliseconds cover one call to
prepare and solve, ending before the independent checks. No warm start or cached planet was supplied.

| N | Control | 31/69 | +100 K | −10% |
| ---: | ---: | ---: | ---: | ---: |
| 4 | 7.91 | 7.97 | 8.21 | 5.84 |
| 8 | 15.56 | 10.92 | 17.94 | 16.71 |
| 16 | 31.13 | Rejected | 32.62 | 32.05 |
