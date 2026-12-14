# Year-zero radial controls

[`Parameters{}`](../@simulation/src/initial-planet/schema/Parameters.hpp) selects 0.85 M⊕ = 5.0763445 × 10²⁴ kg,
30% Fe and 70% Mg₂SiO₄ by mass, with a potential temperature of 2,400 K.
The [JPL Earth mass](credits.md#planetary-astronomy-tidal-spin-evolution--insolation) is M⊕ = 5.97217 × 10²⁴ kg.
The default and [three variants](#sensitivity-of-the-default-planet) pass on the same four-shell grid.
These tables cover S06. See [the S07 column and first stage](motion-startproof.md) for the published state.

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

At 1 M⊕, 30/70 and 2,400 K the input contains 1.791651 × 10²⁴ kg Fe and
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

On `f4a65172` the default was 1 M⊕. A single shell concealed the problem. Calling `prepare({}, 1)` succeeded,
then `solveRadial` gave 156.772152 GPa with a single material temperature.
Since `511d4574` S07 rejects this input during preparation. The minimum of two shells is a
representability condition. At 2,500 K and 1 M⊕, N = 2 gives 169.909054 GPa whereas
N = 3 rejects 175.913524 GPa at the center. For this comparison use the +100 K parameters
in `variants(original)`, prepare each resolution separately and call `solveRadial`.
A covered coarse calculation cannot establish coverage of the refined profile.
The [silicate continuation above 136 GPa](forsterite.md#range-and-purpose) is a model assumption
even at points inside the 170 GPa limit. Convergence of the pressure sweeps cannot validate this continuation.

## Radial convergence and permission to publish

The [coverage tests](../@simulation/test/initial-planet/CoverageTests.cpp) first require a converged
S06 solution on the selected N shells. All ten central pressures below meet the 170 GPa limit on
that grid. The [S07 coverage check](../@simulation/src/initial-planet/fn/VerifyCoverage.hpp) then
decides whether refinement leaves enough evidence to use the selected solution.
A rejection stops publication. Passing this check still requires the separate [3D checks](initial-graph.md).
The refined profiles only check coverage. S07 reconstructs the isentrope on the selected shells.
The tests require exact equality of inventory, geometry, p, T, energy, totals and diagnostics across the call.

| Mass | Fe / silicate | Potential T (K) | N | Selected center (GPa) | S07 coverage | Median check (ms) |
| --- | --- | ---: | ---: | ---: | --- | ---: |
| 1 M⊕ | 30/70 | 2500 | 2 | 169.909054 | Reject | 0.657 |
| 0.90 M⊕ | 31/69 | 2400 | 4 | 165.660349 | Reject | 20.138 |
| 0.90 M⊕ | 31/69 | 2400 | 8 | 169.066883 | Reject | 9.350 |
| 0.85 M⊕ | 30/70 | 2400 | 4 | 155.523100 | Pass | 48.309 |
| 0.85 M⊕ | 31/69 | 2400 | 4 | 157.307101 | Pass | 47.999 |
| 0.85 M⊕ | 30/70 | 2500 | 4 | 154.107482 | Pass | 51.439 |
| 0.765 M⊕ | 30/70 | 2400 | 4 | 141.537969 | Pass | 50.581 |
| 0.88 M⊕ | 30/70 | 2400 | 4 | 160.474214 | Pass | 47.615 |
| 0.88 M⊕ | 31/69 | 2400 | 4 | 162.320434 | Pass | 47.983 |
| 0.88 M⊕ | 30/70 | 2500 | 4 | 158.935229 | Pass | 50.276 |

At 1 M⊕ and 2,500 K the four-shell diagnostic fails at the first midpoint, 170.309796 GPa.
For both [0.90 M⊕ selections](initial-planet.md#coverage-depends-on-the-selected-radial-grid) all 16 refined midpoints
pass, then the center reaches 170.297806 GPa. Of the innermost 1.312244 × 10²¹ kg, the first-shell pressure
integral puts about 3.200408 × 10²⁰ kg above 170 GPa. The 0.88 M⊕ cases serve only as comparisons.

The last column times `verifyCoverage` alone. This bounded test can miss errors beyond the sampled refinements.
The suite also checks a separate 159 kg pure Fe case at 500 K for rounding at adjacent central pressures.

## Sensitivity of the default planet

The [variants](../@simulation/test/initial-planet/ControlInputs.hpp) start from `Parameters{}` at each N.
Change only the ratio to 31/69, only the potential temperature to 2,500 K, or only the mass by −10%.
The inventory test uses decimal expectations in 10²⁴ kg. The specific entropy at 0 Pa is in J/(kg K).

| Case | Total | Fe | Mg₂SiO₄ | s₀ |
| --- | ---: | ---: | ---: | ---: |
| Default | 5.0763445 | 1.52290335 | 3.55344115 | 1064.179581 |
| 31/69 | 5.0763445 | 1.573666795 | 3.502677705 | 1078.063199 |
| +100 K | 5.0763445 | 1.52290335 | 3.55344115 | 1127.598455 |
| −10% | 4.56871005 | 1.370613015 | 3.198097035 | 1064.179581 |

The shell sums give the internal energy U on the [S04 component references](initial-planet.md#preparing-the-radial-input).
Ω is the [spherical binding energy](hydrostatic.md#one-sweep). The later S05 field uses the actual occupied geometry.
The silicate column uses only the silicate mass as denominator. Fe was entirely liquid at the sampled states.
The last column reports the maximum absolute difference between entropy recovered from volume and energy and s₀.

| Case | N | V (10²¹ m³) | R (km) | Central p (GPa) | U (10³¹ J) | Ω (10³² J) | Liquid silicate (%) | Max Δs (J/kg/K) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Default | 4 | 1.04519091 | 6295.5789 | 155.523100 | 1.8086373 | -1.6795990 | 87.08852 | 5.68e-12 |
| 31/69 | 4 | 1.03625326 | 6277.5826 | 157.307101 | 1.8153242 | -1.6843503 | 86.96119 | 4.77e-12 |
| +100 K | 4 | 1.05362314 | 6312.4637 | 154.107482 | 1.8900033 | -1.6756291 | 90.29459 | 5.57e-11 |
| −10% | 4 | 0.95812063 | 6115.6674 | 141.537969 | 1.5432773 | -1.4007844 | 88.09202 | 9.14e-11 |
| Default | 8 | 1.06062769 | 6326.4214 | 158.577571 | 1.8373151 | -1.6884673 | 88.49415 | 1.22e-10 |
| 31/69 | 8 | 1.05167207 | 6308.5649 | 160.416741 | 1.8440095 | -1.6932245 | 88.28353 | 4.71e-11 |
| +100 K | 8 | 1.06820970 | 6341.4607 | 157.160696 | 1.9211641 | -1.6848076 | 90.76192 | 2.77e-11 |
| −10% | 8 | 0.96993061 | 6140.6925 | 144.342851 | 1.5717471 | -1.4086048 | 89.20671 | 4.8e-11 |
| Default | 16 | 1.06053052 | 6326.2282 | 159.732541 | 1.8602286 | -1.6926324 | 87.35940 | 3.18e-11 |
| 31/69 | 16 | 1.05177327 | 6308.7673 | 161.574572 | 1.8666226 | -1.6973729 | 87.22463 | 1.23e-10 |
| +100 K | 16 | 1.06835568 | 6341.7495 | 158.239750 | 1.9431634 | -1.6888547 | 90.13144 | 9.89e-11 |
| −10% | 16 | 0.96904649 | 6138.8262 | 145.313694 | 1.5905718 | -1.4119576 | 88.26035 | 6.03e-11 |

At N = 4 increasing the Fe fraction transfers 5.0763445 × 10²² kg, decreases radius by 17.996 km
and raises central pressure by 1.784 GPa. The signed change in U under a composition change depends on
the component energy origins. Heating increases radius by 16.885 km and the liquid share of the silicate
by 3.2061 percentage points. Removing a tenth of the mass reduces radius by 179.911 km and central pressure by 13.985 GPa.
The signs concern these laws and inputs. There is no prescribed target radius or melt percentage.

Each comparison keeps N fixed. Between N = 8 and N = 16 the default radius changes by just 0.193 km
while the liquid silicate share drops by 1.135 percentage points. Use the [independent integration](initial-reference.md)
for spatial error estimates.

## Profile at four shells

Each pair in the final columns gives mass fraction / volume fraction of the **whole sample**.
Solid Fe has zero of each here. The solid and liquid silicate contributions together retain the full
Mg₂SiO₄ inventory, including the [incongruent-melting approximation](forsterite.md#incongruent-melting).
The four interior rows per case come from the stored shell kilograms, m³ and joules alone.
At q = 0 evaluate S04 at the computed central pressure and s₀. At q = 1 show the **condensed reference**
at 0 Pa. Neither endpoint adds mass. The outer occupied sample is at q = 0.7109375.

| Case | q | p (GPa) | T (K) | ρ (kg/m³) | u (MJ/kg) | s (J/kg/K) | Fe liquid m / V | Silicate solid m / V | Silicate liquid m / V |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Default | 0.0 | 155.52310 | 5131.706 | 6182.335 | 7.033103 | 1064.179581 | 0.30000 / 0.16826 | 0.29287 / 0.34109 | 0.40713 / 0.49065 |
| Default | 0.0078125 | 148.54022 | 4967.303 | 6106.627 | 6.728245 | 1064.179581 | 0.30000 / 0.16771 | 0.22225 / 0.26051 | 0.47775 / 0.57178 |
| Default | 0.0703125 | 125.78696 | 4634.520 | 5898.280 | 5.931733 | 1064.179581 | 0.30000 / 0.16778 | 0.13064 / 0.15764 | 0.56936 / 0.67458 |
| Default | 0.2734375 | 84.01257 | 4170.801 | 5486.825 | 4.617932 | 1064.179581 | 0.30000 / 0.16971 | 0.12341 / 0.15052 | 0.57659 / 0.67977 |
| Default | 0.7109375 | 27.24554 | 3206.322 | 4423.796 | 2.487374 | 1064.179581 | 0.30000 / 0.16480 | 0.06224 / 0.07312 | 0.63776 / 0.76208 |
| Default | 1.0 | 0.00000 | 2400.000 | 3160.485 | 1.585639 | 1064.179581 | 0.30000 / 0.14415 | 0.00000 / 0.00000 | 0.70000 / 0.85585 |
| 31/69 | 0.0 | 157.30710 | 5174.033 | 6241.560 | 7.082491 | 1078.063199 | 0.31000 / 0.17514 | 0.30750 / 0.36010 | 0.38250 / 0.46475 |
| 31/69 | 0.0078125 | 150.23639 | 5007.026 | 6164.148 | 6.773109 | 1078.063199 | 0.31000 / 0.17454 | 0.23735 / 0.27934 | 0.45265 / 0.54612 |
| 31/69 | 0.0703125 | 127.21069 | 4648.265 | 5947.901 | 5.951383 | 1078.063199 | 0.31000 / 0.17440 | 0.12889 / 0.15646 | 0.56111 / 0.66914 |
| 31/69 | 0.2734375 | 84.96308 | 4182.823 | 5532.139 | 4.630817 | 1078.063199 | 0.31000 / 0.17643 | 0.12194 / 0.14963 | 0.56806 / 0.67395 |
| 31/69 | 0.7109375 | 27.55804 | 3214.408 | 4462.686 | 2.498611 | 1078.063199 | 0.31000 / 0.17154 | 0.06220 / 0.07363 | 0.62780 / 0.75484 |
| 31/69 | 1.0 | 0.00000 | 2400.000 | 3184.116 | 1.591094 | 1078.063199 | 0.31000 / 0.15007 | 0.00000 / 0.00000 | 0.69000 / 0.84993 |
| +100 K | 0.0 | 154.10748 | 5098.204 | 6110.435 | 7.062828 | 1127.598455 | 0.30000 / 0.16660 | 0.13695 / 0.16199 | 0.56305 / 0.67140 |
| +100 K | 0.0078125 | 147.20973 | 5000.972 | 6050.710 | 6.819056 | 1127.598455 | 0.30000 / 0.16662 | 0.11198 / 0.13415 | 0.58802 / 0.69923 |
| +100 K | 0.0703125 | 124.68202 | 4783.102 | 5866.784 | 6.116371 | 1127.598455 | 0.30000 / 0.16764 | 0.11135 / 0.13414 | 0.58865 / 0.69822 |
| +100 K | 0.2734375 | 83.23742 | 4305.029 | 5453.251 | 4.792858 | 1127.598455 | 0.30000 / 0.16953 | 0.10422 / 0.12684 | 0.59578 / 0.70363 |
| +100 K | 0.7109375 | 26.96380 | 3306.465 | 4383.386 | 2.637410 | 1127.598455 | 0.30000 / 0.16436 | 0.03990 / 0.04665 | 0.66010 / 0.78898 |
| +100 K | 1.0 | 0.00000 | 2500.000 | 3135.411 | 1.741003 | 1127.598455 | 0.30000 / 0.14517 | 0.00000 / 0.00000 | 0.70000 / 0.85483 |
| −10% | 0.0 | 141.53797 | 4805.082 | 6031.716 | 6.433275 | 1064.179581 | 0.30000 / 0.16722 | 0.14818 / 0.17683 | 0.55182 / 0.65595 |
| −10% | 0.0078125 | 135.21250 | 4725.136 | 5976.873 | 6.222532 | 1064.179581 | 0.30000 / 0.16734 | 0.13117 / 0.15789 | 0.56883 / 0.67478 |
| −10% | 0.0703125 | 114.54564 | 4520.648 | 5799.031 | 5.583323 | 1064.179581 | 0.30000 / 0.16831 | 0.12962 / 0.15687 | 0.57038 / 0.67482 |
| −10% | 0.2734375 | 76.49710 | 4072.911 | 5396.002 | 4.371959 | 1064.179581 | 0.30000 / 0.16998 | 0.12067 / 0.14738 | 0.57933 / 0.68264 |
| −10% | 0.7109375 | 24.78844 | 3144.230 | 4339.598 | 2.373361 | 1064.179581 | 0.30000 / 0.16362 | 0.05415 / 0.06308 | 0.64585 / 0.77330 |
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
| Default | 1506.607707–1506.607738 | 8.779e16 | 5.827e18 | 2.9348e+24 |
| 31/69 | 1506.607707–1506.607738 | 8.679e16 | 5.761e18 | 2.9348e+24 |
| +100 K | 3126.082144–3126.082175 | 1.841e17 | 5.890e18 | 2.9348e+24 |
| −10% | 1506.607707–1506.607738 | 8.686e16 | 5.765e18 | 2.6413e+24 |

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
  and require exact replay of all shell fields for the default at N = 4, 8 and 16.
- At fixed composition, [Benjelloun §4, equations 22–27](credits.md#equilibrium-of-condensed-mixtures)
  gives du = T ds − p dv, so h = u + pv obeys dh = v dp on the isentrope.
  Positive isentropic compressibility makes v nonincreasing with pressure. Between each pair of successive
  midpoints require Δh/Δp to lie between their specific volumes in m³/kg. This checks the sign and size
  of compression work without differentiating a phase boundary or inventing a latent heat term.
- For binary64 products against the decimal inventory table allow 5 × 10⁻¹⁶ relative.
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

On `5a6b3c98` the old default produced nine input failures, then both selected integration suites failed at
171.635952 GPa. After `be625505`, the combined revision `42479f5b` passed 56 core and 2,837 integration checks
in `initialPlanet`, 33 in `initialCoverage` and 1,850 in `isentropic`. The standard CPU run took 3.95 s for
26,161 checks. The separate `initialReference` study took 7.76 s for 15,998 checks. Both include incremental build.
The [expanded reference study](initial-reference.md#numerical-checks-and-cost) runs 19,645 checks.

For the Apple M3 Max measurements (macOS arm64, Apple Clang 21 release), each verbose command ran under `/usr/bin/time -l`.
Five serial runs reproduced all 174 measurement and rejection rows and 11 coverage rows, excluding elapsed time.
Median process time and peak resident size were 0.37 s and 3,227,648 bytes for `initialPlanet`, 0.45 s and
3,031,040 bytes for `initialCoverage`. These totals include the runner. The medians below in milliseconds
cover a single preparation and radial solution before recovery and replay. No warm start or cached planet was supplied.

| N | Default | 31/69 | +100 K | −10% |
| ---: | ---: | ---: | ---: | ---: |
| 4 | 5.88 | 5.82 | 6.30 | 9.74 |
| 8 | 16.96 | 16.78 | 18.12 | 17.36 |
| 16 | 31.40 | 31.14 | 33.37 | 33.30 |
