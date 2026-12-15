# A moving planet against its initial sphere

Build the [standalone CPU study](../@engine/test/planet-reference/PlanetReferenceMain.cpp) in release mode at the repository root. Start a fresh process for each
resolution.

```sh
xmake f -P @app -m release -y
xmake build -P @app -j2 derivean-planet-reference-tests
/usr/bin/time -l .out/engine/derivean-planet-reference-tests 200 10
/usr/bin/time -l .out/engine/derivean-planet-reference-tests 200 100 pair
```

Each independent world uses four radial shells, zero empty margin and two workers including the caller. The [S07 input](initial-planet.md) is 5.0763445 × 10²⁴ kg
total, 30% Fe and 70% Mg₂SiO₄ by mass, 2,400 K potential temperature and 0 Pa at the free face. The nominal [G](credits.md#physical-constants-and-blackbody-color)
stays fixed. S08 uses seeds 42 and 43, mixing length 3,000,000 m, amplitudes 0, 0.005 and the default 0.01. The no-argument run includes 800 and 3,200 volumes.
The equilibrated 50 and 600 s graph measurements below cover 200 volumes only. See [the separate short study](motion-reference.md#equilibrated-800-volume-result)
for measurements at 800 volumes.

Measure k = 0, revision 1 at time zero. With N = 14,415,511,680,000,000 Deep Time intervals, five 10 s roots reach k = 5, revision 6 at **50 s**. Each root can
subdivide. The second argument selects 10 or 100 s per root. The optional third argument selects a single `zero`, `42` or `43` history for diagnostics, `pair` for
six roots with seed 42 at 0 and 0.01, or `all` for six five-root runs.

## Reference and geometry

Use the [independent pressure-coordinate integration](initial-reference.md) of the S04 isentrope with [Seager et al. (2007), §2, equations
1–3](credits.md#hydrostatic-equilibrium). The equations specify spherical hydrostatic equilibrium. The hot material law, phase transitions and validity limits come
from S04. The independent calculation solves for the central pressure at the specified total mass, and shares the material laws, their endpoint treatment and G with
production. It checks the integration and projection given those inputs. The experimental coverage remains that of [S04](thermodynamics.md) and its
[limits](thermal-limits.md).

Require convergence at 256, 512 and 1,024 subdivisions in pressure coordinates. For central pressure, radius, internal energy and gravitational energy the last
difference must be at most one quarter of the preceding difference. The upper bounds are 30 kPa, 1 m and 10⁻⁶ of each extensive energy. For 512 fixed radii from
R/512 to R the last two fields must agree within 10⁻⁴ m/s², one tenth of the field error reporting resolution of 0.001 m/s². Between tabulated radii interpolate
cumulative mass in r³ and keep the enclosed mass fixed beyond the surface.

The point comparisons use [Newton, Principia I.XII, Propositions LXX and LXXIV](credits.md#spherical-gravity-controls). Compare three fields at each Cartesian
position.

- The production S05 field given the actual tetrahedra and their total masses.
- The field of concentric constant-density spherical shells with the
  same masses and occupied volumes as the four occupied S07 layers.
- The field of the converged spherical reference with its continuous radial
  density profile.

The vector difference from the production field to the second measures the combined effect of facets, density variations within each layer and numerical S05
evaluation. The difference between the two spherical fields measures the occupied radial profile. The [site calculation](motion-reference.md#separating-the-errors)
separates density redistribution, facet geometry and the difference between occupied and nominal shell volumes. Add the vectors before taking the magnitude to get
the total discrepancy. The separate [S05 controls](gravity-spheres.md) test the gravity law for a uniform sphere and quantify its numerical evaluation and shape
approximation with a matched source distribution.

For each occupied S07 shell record the nearest plane foot and furthest vertex from the origin. Compare the radii both to the sphere of equal occupied volume and to
the converged sphere at equal enclosed mass. Add the signed equivalent-radius difference to each angular offset to get the signed discrepancy from the independent
profile. The field probes use the origin, the two positions (−2496000, 1872000, 2340000) m and (4400000, −1800000, 1200000) m, the two extremal positions of each
shell, and (6963345.85786, 0, 0) m. Shell-extrema positions follow the coarse geometry and can differ between resolutions. Within one resolution all seeds use the
same Cartesian probes.

## Inventory and forces

At each measured endpoint [sum the inventory](../@engine/test/planet-reference/Inventory.cpp) with compensated binary64 sums. Demand local zero momentum at
initialization. Include S05 self and pair binding once, and the moment of each force about the planet origin plus its intrinsic couple. The force and torque budgets
are 64 binary64 epsilons times Σ|F| and Σ(|r||F| + |τ|) respectively, allowing for rounded contributions before cancellation. Scaling by |r × F + τ| after
cancellation falsely rejected near-radial loads. Use the same relative allowance for mass and the extensive starting inventory.

At k = 0 check identical corners and mass within the [10⁻¹² projection budget](hydrostatic-geometry.md#inventory-and-numerical-limits) per owner. Use the
instantaneous pressure and gravity accelerations of the shared motion basis times owner mass. Report the largest resultant in newtons with its position, the largest
acceleration and mass-weighted RMS acceleration. Record changes in Fe fraction, recovered temperature, pressure, force and point field. See [the independent initial
load](motion-reference.md#independent-initial-load) for the corresponding 3D prediction.

For each accepted interval require exact coverage and check [independent balances](motion-reference.md#independent-inventory) on the initial and final matter and S05
binding energies. Check the entire history again against the sum of those energy budgets. These short histories require unchanged material identities with uniform
density per tetrahedron. A repartition would need a new correspondence check.

After motion compare fields at the same twelve positions and the last exterior intersection on each of four fixed rays. Use the two interior probe directions and the
initial nearest and furthest surface extrema. The final radius discrepancy equals the initial occupied equivalent-radius error plus the angular offset plus the
actual ray displacement. That displacement includes any unseeded movement. A ray exit need not follow one material vertex.

For paired runs [restart the production graph](../@engine/test/planet-reference/Refinement.cpp) with the same physical inputs. Compare the initial matter, including
the absence of gradients. If d is the shortest accepted substep anywhere in the original history, split every root of duration T into ⌊T/d⌋ + 1 roots by multiplying
N by this integer. This uses the longest uniform subdivision strictly below d that retains each original boundary. Finer steps can make the [unmixed work
unresolvable](motion-reference.md#first-step-and-numerical-resolution). Check every accepted duration and balance again, with exact rational boundary times. The
final physical time is identical and the revision number changes. Both histories use S02, S03 and the same equations. This measures sensitivity to the time partition.

[Compare](../@engine/test/planet-reference/Evolution.cpp) both seeds against zero and each other at both amplitudes and each seed against its half-strength case. For
each observable, require the difference to exceed the largest absolute unseeded movement plus both runs' refinement changes and the control's refinement change.
In a contrast against zero the control contribution enters twice. Refinement can both reduce the signal and increase the unseeded drift. Use maxima of vector distances over field probes and of absolute displacements over rays, and the absolute kinetic energy difference.
Initial kinetic energy is zero. Zero-amplitude histories must agree exactly on all three quantities and total occupied volume change.

At the first 10 s boundary [compare the two strengths](../@engine/test/planet-reference/FirstResponse.cpp) after subtracting the unmixed velocities.
Weight each volume by √(m/M) and compare the vectors to the changes predicted from the initial accelerations times 10 s. Require positive full–half dot products
for predicted and measured changes. Both the smaller norm and the decrease from full to half must exceed the sum of both prediction errors.
This checks the graph against its initial loads. The [independent dual calculation](motion-reference.md) checks those loads at two sites.
No ordering is assumed at later times.

## Cost

The elapsed and process CPU timings cover each initializer and production boundary call, excluding reference construction and the measurement passes. Report S01
field and index allocated bytes, and counted thermal and gravity payload bytes. The latter include material phase entries, S05 per-volume mechanics and gravity
masses, excluding spare capacity. macOS `time -l` measures peak resident bytes across the complete process, including the reference and the retained S07 control.
There is no separate per-case process peak.

## Equilibrated 200-volume planet

This section uses `38f03df3` in release mode on a shared macOS arm64 host. Repeated graph runs at 800 and 3,200 volumes and all Windows x64 runs remain unmeasured here.
Equilibration increased the equivalent radius from 6,307,097.577 to 6,309,824.749 m. At k = 0 the inventory was 1.05230225 × 10²¹ m³, U = 1.83681940 × 10³¹ J
and Ω = −1.67942075 × 10³² J. The unmixed mass-weighted RMS acceleration of volume means was 2.6904 × 10⁻⁷ m/s². At the first interior probe the combined facet and
density discrepancy was 0.124930 m/s² and the occupied profile discrepancy was 0.100952 m/s². Their vector sum had magnitude 0.026280 m/s².

At 10 s the mass-weighted RMS velocity differences from zero at full and half amplitude were 0.083875 and 0.041912 m/s for seed 42, and 0.132899 and 0.066385 m/s for seed 43.
The full–half cosines were 0.999963 and 0.999985 and both sums of prediction errors were below 1.17 × 10⁻¹⁴ m/s.

The first interior ray began 329,952.177 m below the occupied equivalent radius, itself 20,489.667 m below the pressure reference. At 50 s the ray moved
−0.0000803 m without mixing, −0.716481 and +1.138022 m for seeds 42 and 43 at full strength, and −0.357980 and +0.569198 m at half strength. For both mixed seed-43 runs,
the shortest substep was 5 s and refined histories used fifteen roots of 10/3 s. All others used ten 5 s roots for refinement. The zero controls agreed exactly. Each
entry gives the observed difference followed by the unseeded drift plus time refinement changes.

| Time | Contrast | Field (m/s²) | Radius (m) | Kinetic energy (J) |
| ---: | --- | ---: | ---: | ---: |
| 50 s | 43−42 at 0.01 | 3.201 × 10⁻⁴ / 1.288 × 10⁻⁶ | 6.471 / 0.02032 | 8.898 × 10²³ / 1.042 × 10²² |
| 50 s | 43−42 at 0.005 | 1.599 × 10⁻⁴ / 6.516 × 10⁻⁷ | 3.236 / 0.01072 | 2.219 × 10²³ / 2.600 × 10²¹ |
| 50 s | 42 full−half | 4.818 × 10⁻⁵ / 6.514 × 10⁻⁷ | 2.343 / 0.02322 | 5.134 × 10²³ / 4.215 × 10²¹ |
| 50 s | 43 full−half | 1.458 × 10⁻⁴ / 1.288 × 10⁻⁶ | 0.892 / 0.00782 | 1.181 × 10²⁴ / 8.807 × 10²¹ |
| 600 s | 42−zero at 0.01 | 0.00329525 / 1.064 × 10⁻⁵ | 790.688 / 0.97336 | 8.760 × 10²³ / 3.307 × 10²¹ |
| 600 s | 43−zero at 0.01 | 0.00488624 / 1.314 × 10⁻⁵ | 1,272.835 / 0.90025 | 2.538 × 10²⁴ / 1.636 × 10²² |
| 600 s | 43−42 at 0.01 | 0.00813729 / 2.231 × 10⁻⁵ | 2,063.523 / 1.62639 | 1.662 × 10²⁴ / 1.967 × 10²² |

All 112 interval and history checks passed at 50 s. The maximum independent energy discrepancy was 6.896 × 10¹⁹ J, with at most 10.4% of any exchange budget spent.
Maximum linear, angular and center errors were 9.12 × 10¹⁰ kg m/s, 2.25 × 10¹⁸ kg m²/s and 2.15 × 10⁻¹⁰ m. The six cases with refinements took 193.99 s elapsed,
209.32 s user CPU and 12,156,928 peak resident bytes. Seed 42 at 0.01 took 7.801 CPU seconds to initialize, 0.778 for the first 10 s and 1.16–1.21 per later root.
Fields and index used 70,784 bytes at k = 5. Extrapolating to N gives roughly 5 × 10⁸ CPU years. Long-term feasibility and stability remain unknown.

For the extra 600 s pair, copy `PlanetReferenceMain.cpp` under `.out`, change 42 to 43 only in the `pair` branch (lines 155–156) and rebuild that object.
Relink with the other objects unchanged and run `200 100 pair`. The printed control balances agreed. The last row uses the printed probe vectors, ray shifts, kinetic energies and refinement
errors from both processes. On the first ray, the control and seeds 42 and 43 moved +0.01024, +205.552 and +212.548 m. The radius column uses all four rays.

For six 100 s roots the control and full-strength seeds 42 and 43 used 59, 60 and 60 substeps with minima 5.261112, 2.651283 and 3.950624 s. Refinement used 120,
228 and 156 roots. Before pressure increment control (`8dbff962` with `1d1a12d3`), the control and 42 used 42 and 44 substeps and 120 and 114 refined roots.
The largest shifts were 0.271706, 972.648 and 1,604.986 m at corner 3 of owners 141, 142 and 169 respectively. Differences from the control there were 972.759
and 1,604.921 m for seeds 42 and 43. All 364 and 292 balance checks passed without exhausting S03 or reaching the S04 domain limit. Maximum energy discrepancies were 1.603 × 10²⁰
and 2.504 × 10²⁰ J. The first 5 s unmixed step used 2.070 × 10¹⁶ J of 1.995 × 10¹⁷ J. Elapsed and user CPU times were 536.41 and 523.17 s for 42, 458.59 and
448.49 s for 43, with 12,025,856 and 12,320,768 peak resident bytes.

## Four-shell redistribution before vertex equilibration

These intermediate runs used study `1184f7f7` over `980a9e2e` on macOS arm64 in release mode. The S07 sphere took 21 iterations with radius 6,307,097.577 m,
**23,216.839 m below** the pressure reference. Its central pressure was 157.861746 GPa. The volumes on either grid summed to 1.0509383961 × 10²¹ m³ and U =
1.842492019 × 10³¹ J. The radial binding estimate was −1.686958837 × 10³² J. The actual field at the first interior probe differed from the equivalent-shell field by
0.136636 and 0.063608 m/s². At 800 the individual facet and density vector norms were 0.018653 and 0.054774 m/s².

| Volumes | S05 binding (10³² J) | Zero RMS (m/s²) | First ray shape (m) | First ray shift at 50 s, zero / 42 / 43 (m) | 43−42 max field change (m/s²) | 43−42 max ray shift (m) |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 200 | −1.679833147 | 0.11755 | −341,170.88 | +10.031 / +9.108 / +10.975 | 0.00014863 | 4.427 |
| 800 | −1.686312746 | 0.09984 | −100,186.41 | −48.457 / −52.080 / −42.772 | 0.00024242 | 9.308 |

The original four-history processes took 60.32 and 259.36 s with peak resident sizes 7,421,952 and 16,662,528 bytes, before adding the shorter-step history. The zero
controls agreed exactly. The displacement due to incomplete initial equilibrium was common to both seeds and usually larger than their difference.

Repeating on `73be47d6` with the independent balance and refinement checks rejected the 43−zero kinetic contrast on 200 volumes after 50 s. Its 6.949 × 10²³ J
difference fell below 7.695 × 10²³ J of summed 10 to 5 s discrepancies. The field and ray contrasts cleared their respective checks.

At 200, N = 1,441,551,168,000,000 covered 600 s with six 100 s roots. Both seed-42 histories reached 600 s. This follow-up selected two corners on the same initial
ray after examining the movement. At 10 s the inner corner of owner 82 moved 32.460 m without mixing and 33.389 m with it, a 0.967 m vector difference. It initially
had radial pressure and gravity contributions +9.242 and −8.606 m/s². The surface corner of owner 142 started at +9.192 and −9.189 m/s². By 200 s the unmixed surface
pressure contribution reached +9.907 against −9.188 m/s². At 600 s it was +8.510 against −9.112 m/s² and the radial speed was still +106.24 m/s. This surface corner
moved 64,653.65 m at zero mixing, with radial component 62,155.09 m and tangential length 17,799.99 m. Its mixed displacement was 65,572.03 m. The vector difference
of 923.65 m excludes attributing the large common motion to S08.

## Historical stationary measurements before S10

The following two groups of runs use the old uniform-density shells, 16 Deep Time intervals and four workers. The force estimator summed parent-bin S05 forces and
applied the S06 pressure reconstruction to volume-weighted pressure. The computed residual differs from the acceleration represented by shared S10 vertices. The old
k = 5 time was 45,048,474,000,000,000 s. No physical motion was included then.

### Starting measurements

Production revision `c0c59141`, study `ebe8fc7`, macOS 27.0.1 arm64 on Apple M3 Max, release. The 15 initializations at k=0 completed in 137.15 s including the
reference and diagnostic reads. Peak process residence was 25,214,976 bytes. With both zero-amplitude seeds, the S08 inventory, clock and binding energy equaled the
corresponding S07 state on all three grids.

The independent sphere at 1,024 subdivisions had R = 6,330,314.416 m, central pressure 160.08073165 GPa, internal energy 1.866242686 × 10³¹ J and binding energy
−1.693852698 × 10³² J. From 512 to 1,024 the differences were 0.00661 m, 268 Pa, 7.33 × 10²² J and −1.22 × 10²⁴ J. The largest field drift was 4.54 × 10⁻⁵ m/s². The
production radial solution took 42 sweeps on each grid, with an equivalent radius 34,735.505 m below the reference and central pressure 4.55763 GPa lower. Its
internal energy was 1.808637276 × 10³¹ J, and the spherical S06 binding energy was −1.679598965 × 10³² J.

The following surface ranges are signed distances. The field columns are maximum vector error magnitudes over the fixed probes and shell extrema. The same probe need
not produce all three maxima.

| Initial volumes | Shape offset from equivalent radius (m) | Offset from independent surface (m) | Shape field error (m/s²) | Profile field error (m/s²) | Total field error (m/s²) |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 200 | −381,980 to +1,146,144 | −416,716 to +1,111,409 | 0.886 | 0.322 | 0.886 |
| 800 | −143,109 to +290,432 | −177,845 to +255,697 | 0.369 | 0.240 | 0.369 |
| 3,200 | −40,398 to +72,658 | −75,133 to +37,922 | 0.114 | 0.240 | 0.240 |

| Initial volumes | Zero max resultant (N) | Zero RMS residual (m/s²) | Seed 42 vs zero max Δ resultant (N) | Seed 43 vs zero max Δ resultant (N) | Seed 43 vs 42 max Δ resultant (N) | Seed 43 vs 42 max Δ pressure (GPa) |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 200 | 9.304 × 10²² | 1.412 | 1.048 × 10²¹ | 1.395 × 10²¹ | 1.767 × 10²¹ | 0.594 |
| 800 | 1.217 × 10²² | 0.665 | 2.537 × 10²⁰ | 4.090 × 10²⁰ | 5.407 × 10²⁰ | 0.768 |
| 3,200 | 1.577 × 10²¹ | 0.342 | 1.099 × 10²⁰ | 1.330 × 10²⁰ | 1.623 × 10²⁰ | 0.807 |

The seed pair changed Fe mass fraction by up to 0.001864, 0.002536 and 0.002609 respectively. Maximal volume-weighted temperature differences were 7.726 K, 9.563 K
and 10.103 K. At each resolution the seed pair shared the initial geometry and per-volume total mass. Every probed surface ray and field vector agreed exactly.
Seeded and zero runs at the same resolution had the same summed internal and gravitational energy. Total occupied volume was 1.0451909125 × 10²¹ m³. Component masses
were 1.52290335 × 10²⁴ kg and 3.55344115 × 10²⁴ kg to binary64 rounding. Local and total momentum, angular momentum and kinetic energy were zero. The maximum summed
S05 gravitational force over any single planet was 1.948 × 10⁸ N and the maximum summed gravitational torque was 5.740 × 10¹⁴ N m, both within their respective
pre-cancellation allowances.

The seed changes in pressure are distinguishable by comparing the paired initial states. The maximum seed-dependent resultant is 1.9%, 4.4% and 10.3% of the maximum
zero-amplitude residual respectively. These are ratios of maxima over a grid. For the 800-volume zero run the maximum occurs at the centroid (−363708.524,
−5262801.508, −2234995.530) m. Its resultant is (9.192 × 10²¹, −7.452 × 10²¹, 2.834 × 10²¹) N. Attribution at any one site requires the paired control at that site.
With four shells the finer angular mesh already leaves a radial field discrepancy of up to 0.240 m/s² at the tested positions.

| Initial volumes | S07 wall (s) | Zero 42 / 43 wall (s) | Seeded 42 / 43 wall (s) | Fields + index (B) | Thermal + gravity payload (B) | Actual S05 binding energy (J) |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 200 | 0.842 | 0.784 / 0.788 | 0.788 / 0.783 | 44,256 | 57,600 | −1.672843103 × 10³² |
| 800 | 3.335 | 3.129 / 3.123 | 3.168 / 3.140 | 176,880 | 230,400 | −1.679044338 × 10³² |
| 3,200 | 22.534 | 21.886 / 26.022 | 21.943 / 21.913 | 731,360 | 921,600 | −1.679561525 × 10³² |

These elapsed times are single calls while other work ran on the machine. For example, the zero-amplitude 3,200-volume call took 4.135 s longer with seed 43 than
with seed 42, while its process CPU time differed by 0.672 s and the resulting state was identical.

### Adaptive measurements

Production revision `b99b6de6`, study `b87e6b86`, on the same macOS arm64 host and release configuration. The four live runs per resolution each passed through all
five boundaries using the production controller's boundary calculation. Across both seeds and all resolutions the zero-amplitude inventories and probed readings at k
= 5 matched k = 0. At amplitude 0.01 both seeds split two owners at k = 1, each into two children, and kept the resulting count through k = 5.

| Initial volumes | Actual at k = 5 | Seed 42 / 43 k = 0 wall (s) | Seed 42 / 43 split wall (s) | Seed 42 / 43 split CPU (s) | Seed 42 / 43 fields + index at k = 5 (B) | Thermal + gravity payload at k = 5 (B) |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 200 | 202 | 0.807 / 0.816 | 0.714 / 0.726 | 0.796 / 0.807 | 44,656 / 44,688 | 58,176 |
| 800 | 802 | 3.264 / 3.454 | 3.052 / 3.079 | 3.376 / 3.406 | 177,344 / 177,312 | 230,976 |
| 3,200 | 3,202 | 23.575 / 32.211 | 44.646 / 23.279 | 28.086 / 23.307 | 731,744 / 731,760 | 922,176 |

The split time includes production remapping and rebuilding S04 and S05. The two 3,200-volume wall times differ by 21.37 s with a 4.78 s process CPU difference.
These single observations share the host with other work. The complete study took 222.09 s and reached 37,928,960 bytes peak process residence. This total includes
extra steps, probes and simultaneous retained snapshots relative to the starting measurement.

| Initial volumes | k = 0 to k = 5 max Δ point field, either seed (m/s²) | k = 0 to k = 5 max Δ parent resultant, either seed (N) | Seed 42 / 43 Δ S05 binding energy (J) | Seed 43 vs 42 max Δ resultant at k = 5 (N) |
| ---: | ---: | ---: | ---: | ---: |
| 200 | 2.111 × 10⁻¹⁵ | 3.634 × 10¹⁷ | +4.324 × 10²² / +6.281 × 10²² | 1.767 × 10²¹ |
| 800 | 1.273 × 10⁻¹⁵ | 1.650 × 10¹⁷ | +6.141 × 10²¹ / +2.363 × 10²⁰ | 5.407 × 10²⁰ |
| 3,200 | 9.055 × 10⁻¹⁶ | 1.933 × 10¹⁶ | +2.227 × 10²¹ / −8.831 × 10¹⁹ | 1.623 × 10²⁰ |

All compared surface ray distances and parent Fe mass fractions agreed exactly before and after the splits. The greatest parent pressure and temperature shifts were
1.37 × 10⁻⁴ Pa and 2.73 × 10⁻¹² K. Component mass and geometric volume met the stated budgets. The sums of internal and kinetic energy remained numerically equal,
with zero local momentum. The largest binding-energy change was 3.76 × 10⁻¹⁰ relative to the starting magnitude. S05 evaluates a new partition of the same density
field. The change quantifies numerical integration sensitivity to its partition. The tightest angular balance was for seed 42 on the 3,202-volume state, 1.213 × 10¹⁵
N m against a 1.284 × 10¹⁵ N m allowance.

The split preserves the physical density and phase inventory on both sides of the selected interface. Consequently, the global shape error, four-shell profile
discrepancy and relative scale of the seed pressure signal remain those of the initial mesh. This study covers CPU measurements on macOS arm64. The Windows build and
in-game presentation are outside these measurements.
