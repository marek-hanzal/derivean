# The year-zero planet against a sphere

Build the [standalone CPU study](../@engine/test/planet-reference/PlanetReferenceMain.cpp)
from the repository root. Start a fresh process for the complete matrix.

```sh
xmake f -P @app -m release -y
xmake build -P @app -j2 derivean-planet-reference-tests
/usr/bin/time -l .out/engine/derivean-planet-reference-tests
```

The study uses empty stores and runs 200, 800 and 3,200 initial tetrahedra
as separate planets. Each has four radial shells, zero empty margin, 16
configured Deep Time intervals and a four-thread queue including the caller.
It measures revision 1 at k = 0, with elapsed time exactly zero.
The live graph additionally runs five boundaries and measures revision 6
at k = 5, with exact elapsed time 45,048,474,000,000,000 s. The S09e
partition changes spatial support. No mechanical evolution, source, flux,
external force or work occurs during these boundaries. The [S07 input](initial-planet.md) is 5.0763445 × 10²⁴ kg total, 30% Fe and
70% Mg₂SiO₄ by mass, 2,400 K potential temperature and 0 Pa at the free face.
The nominal [G](credits.md#physical-constants-and-blackbody-color) is fixed
throughout. For S08 use the same physical input, seeds 42 and 43, mixing
length 3,000,000 m, and amplitudes 0 and 0.01.

## Reference and geometry

Use the [independent pressure-coordinate integration](initial-reference.md)
of the S04 isentrope with [Seager et al. (2007), §2, equations 1–3](credits.md#hydrostatic-equilibrium).
The equations specify spherical hydrostatic equilibrium. The hot material
law, phase transitions and validity limits come from S04. The independent
calculation solves for the central pressure at the specified total mass, and
shares the material laws, their endpoint treatment and G with production.
It checks the integration and projection given those inputs. The experimental
coverage remains that of [S04](thermodynamics.md) and its [limits](thermal-limits.md).

Require convergence at 256, 512 and 1,024 subdivisions in pressure
coordinates. For central pressure, radius, internal energy and gravitational
energy the last difference must be at most one quarter of the preceding
difference. The upper bounds are 30 kPa, 1 m and 10⁻⁶ of each extensive
energy. For 512 fixed radii from R/512 to R the last two fields must agree
within 10⁻⁴ m/s², one tenth of the field error reporting resolution of
0.001 m/s². Between tabulated radii interpolate cumulative mass in r³ and
keep the enclosed mass fixed beyond the surface.

The point comparisons use [Newton, Principia I.XII, Propositions LXX and LXXIV](credits.md#spherical-gravity-controls).
At the same Cartesian position evaluate:

- The production S05 field given the actual tetrahedra and their total masses.
- The field of concentric constant-density spherical shells with the
  same masses and occupied volumes as the four-shell S06/S07 projection.
- The field of the converged spherical reference with its continuous radial
  density profile.

The vector difference from the production field to the second measures
the angular shape and the numerical evaluation of S05 on that shape. The
difference between the two spherical fields measures the radial profile.
Add the vectors before taking the magnitude to get the total discrepancy.
The separate [S05 controls](gravity-spheres.md) test the gravity law for a
uniform sphere and quantify its numerical evaluation and shape approximation
with a matched source distribution.

For each projected S06 shell record the nearest plane foot and furthest
vertex from the origin. Compare the radii both to the sphere of equal
occupied volume and to the converged sphere at equal enclosed mass.
Add the signed equivalent-radius difference to each angular offset to get
the signed discrepancy from the independent profile. The field probes
use the origin, the two positions (−2496000, 1872000, 2340000) m and
(4400000, −1800000, 1200000) m, the two extremal positions of each shell,
and (6963345.85786, 0, 0) m. Shell-extrema positions follow the coarse
geometry and can differ between resolutions. Within one resolution all
seeds use the same Cartesian probes.

## Inventory and forces

At each measured publication, sum occupied volume, Fe and Mg₂SiO₄ mass and internal
joules using compensated binary64 sums. Demand local zero momentum at
initialization and measure total kinetic energy and the linear and angular
momentum about the origin. Include S05 self and pair binding energy once.
The gravitational force and torque sums include the reported force at
each volume centroid and its intrinsic couple. The numerical allowance is
64 binary64 epsilons times the sum of magnitudes before cancellation, to
cover rounded leaf terms and final accumulation. The mass and extensive
inventory checks use the same relative allowance. An energy comparison
between two partitions includes any change in the evaluated S05 binding
energy. There is no physical evolution over this comparison.

For the force comparison keep the same initial tetrahedra as integration
regions in each run. Bin each volume by the initial volume containing its
centroid and check the summed volume and mass in every bin. The 10⁻¹²
relative allowance covers the [projection and geometry arithmetic](hydrostatic-geometry.md#inventory-and-numerical-limits).
Use volume-weighted pressure as the sample for the [S06 traction reconstruction](hydrostatic-balance.md)
on the original faces and sum the S05 forces on all constituents in the
bin. Record the vector and coordinates of the largest local `|Fpressure +
Fgravity|` in newtons, the maximum residual per mass and the mass-weighted
RMS acceleration. The reconstructed pressure resultant is a diagnostic
on original volumes. It neither supplies traction to S10 nor represents
the pressure force on an individual refined child. The continuum at the
same imposed inputs is in hydrostatic balance.

At a fixed initial resolution compare `seed42 − zero`, `seed43 − zero` and
`seed43 − seed42` on those original volumes and the same Cartesian probes.
Report maximum changes in Fe mass fraction, volume-weighted temperature
and pressure, parent gravity force, parent resultant, point gravity and
surface ray distance. The four rays follow the two fixed interior probe
directions and the nearest and furthest surface extrema of the control.
The temperature comparison preserves the individual recovered states in
the average. It introduces no thermodynamic recovery from mean temperature.

## Cost

The elapsed and process CPU timings cover each initializer and production
boundary call, excluding reference construction and the measurement passes. Report S01 field and
index allocated bytes, and counted thermal and gravity payload bytes. The
latter include material phase entries, S05 per-volume mechanics and
gravity masses, excluding spare capacity. macOS `time -l` measures peak
resident bytes across the complete process, including the reference and the
retained S06/S07 control. There is no separate per-case process peak.

## Starting measurements

Production revision `c0c59141`, study `ebe8fc7`, macOS 27.0.1 arm64
on Apple M3 Max, release. The 15 initializations at k=0 completed in 137.15 s
including the reference and diagnostic reads. Peak process residence was
25,214,976 bytes. With both zero-amplitude seeds, the S08 inventory,
clock and binding energy equaled the corresponding S07 state on all
three grids.

The independent sphere at 1,024 subdivisions had R = 6,330,314.416 m,
central pressure 160.08073165 GPa, internal energy 1.866242686 × 10³¹ J
and binding energy −1.693852698 × 10³² J. From 512 to 1,024 the
differences were 0.00661 m, 268 Pa, 7.33 × 10²² J and −1.22 × 10²⁴ J.
The largest field drift was 4.54 × 10⁻⁵ m/s². The production radial
solution took 42 sweeps on each grid, with an equivalent radius 34,735.505 m
below the reference and central pressure 4.55763 GPa lower. Its internal
energy was 1.808637276 × 10³¹ J, and the spherical S06 binding energy was
−1.679598965 × 10³² J.

The following surface ranges are signed distances. The field columns
are maximum vector error magnitudes over the fixed probes and shell extrema.
The same probe need not produce all three maxima.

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

The seed pair changed Fe mass fraction by up to 0.001864, 0.002536 and
0.002609 respectively. Maximal volume-weighted temperature differences
were 7.726 K, 9.563 K and 10.103 K. At each resolution the seed pair
shared the initial geometry and per-volume total mass. Every probed
surface ray and field vector agreed exactly. Seeded and zero runs at the
same resolution had the same summed internal and gravitational energy.
Total occupied volume was 1.0451909125 × 10²¹ m³. Component masses were
1.52290335 × 10²⁴ kg and 3.55344115 × 10²⁴ kg to binary64 rounding.
Local and total momentum, angular momentum and kinetic energy were zero.
The maximum summed S05 gravitational force over any single planet was
1.948 × 10⁸ N and the maximum summed gravitational torque was
5.740 × 10¹⁴ N m, both within their respective pre-cancellation allowances.

The seed changes in pressure are distinguishable by comparing the paired
initial states. The maximum seed-dependent resultant is 1.9%, 4.4% and
10.3% of the maximum zero-amplitude residual respectively. These are ratios
of maxima over a grid. For the 800-volume zero run the maximum occurs at
the centroid (−363708.524, −5262801.508, −2234995.530) m. Its resultant is
(9.192 × 10²¹, −7.452 × 10²¹, 2.834 × 10²¹) N. Attribution at any one site
requires the paired control at that site. Before interpreting
S10 motion from these initial conditions, quantify the rest-state error
at the affected place and scale, including convergence in both angular
and radial resolution and a controlled seeded pair. With four shells
the finer angular mesh already leaves a radial field discrepancy of
up to 0.240 m/s² at the tested positions.

| Initial volumes | S07 wall (s) | Zero 42 / 43 wall (s) | Seeded 42 / 43 wall (s) | Fields + index (B) | Thermal + gravity payload (B) | Actual S05 binding energy (J) |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 200 | 0.842 | 0.784 / 0.788 | 0.788 / 0.783 | 44,256 | 57,600 | −1.672843103 × 10³² |
| 800 | 3.335 | 3.129 / 3.123 | 3.168 / 3.140 | 176,880 | 230,400 | −1.679044338 × 10³² |
| 3,200 | 22.534 | 21.886 / 26.022 | 21.943 / 21.913 | 731,360 | 921,600 | −1.679561525 × 10³² |

These elapsed times are single calls while other work ran on the machine.
For example, the zero-amplitude 3,200-volume call took 4.135 s longer
with seed 43 than with seed 42, while its process CPU time differed by
0.672 s and the resulting state was identical.

## Adaptive measurements

Production revision `b99b6de6`, study `b87e6b86`, on the same macOS
arm64 host and release configuration. The four live runs per resolution
each passed through all five boundaries using the production controller's
boundary calculation. Across both seeds and all resolutions the
zero-amplitude inventories and probed readings at k = 5 matched k = 0.
At amplitude 0.01 both seeds split two owners at k = 1, each into two
children, and kept the resulting count through k = 5.

| Initial volumes | Actual at k = 5 | Seed 42 / 43 k = 0 wall (s) | Seed 42 / 43 split wall (s) | Seed 42 / 43 split CPU (s) | Seed 42 / 43 fields + index at k = 5 (B) | Thermal + gravity payload at k = 5 (B) |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 200 | 202 | 0.807 / 0.816 | 0.714 / 0.726 | 0.796 / 0.807 | 44,656 / 44,688 | 58,176 |
| 800 | 802 | 3.264 / 3.454 | 3.052 / 3.079 | 3.376 / 3.406 | 177,344 / 177,312 | 230,976 |
| 3,200 | 3,202 | 23.575 / 32.211 | 44.646 / 23.279 | 28.086 / 23.307 | 731,744 / 731,760 | 922,176 |

The split time includes production remapping and rebuilding S04 and S05.
The two 3,200-volume wall times differ by 21.37 s with a 4.78 s process
CPU difference. These single observations share the host with other work.
The complete study took 222.09 s and reached 37,928,960 bytes peak process
residence. This total includes extra steps, probes and simultaneous retained
snapshots relative to the starting measurement.

| Initial volumes | k = 0 to k = 5 max Δ point field, either seed (m/s²) | k = 0 to k = 5 max Δ parent resultant, either seed (N) | Seed 42 / 43 Δ S05 binding energy (J) | Seed 43 vs 42 max Δ resultant at k = 5 (N) |
| ---: | ---: | ---: | ---: | ---: |
| 200 | 2.111 × 10⁻¹⁵ | 3.634 × 10¹⁷ | +4.324 × 10²² / +6.281 × 10²² | 1.767 × 10²¹ |
| 800 | 1.273 × 10⁻¹⁵ | 1.650 × 10¹⁷ | +6.141 × 10²¹ / +2.363 × 10²⁰ | 5.407 × 10²⁰ |
| 3,200 | 9.055 × 10⁻¹⁶ | 1.933 × 10¹⁶ | +2.227 × 10²¹ / −8.831 × 10¹⁹ | 1.623 × 10²⁰ |

All compared surface ray distances and parent Fe mass fractions agreed
exactly before and after the splits. The greatest parent pressure and
temperature shifts were 1.37 × 10⁻⁴ Pa and 2.73 × 10⁻¹² K. Component
mass and geometric volume met the stated budgets. The sums of internal
and kinetic energy remained numerically equal, with zero local momentum.
The largest binding-energy change was 3.76 × 10⁻¹⁰ relative to the
starting magnitude. S05 evaluates a new partition of the same density
field. The change quantifies numerical integration sensitivity to its
partition. The tightest angular balance
was for seed 42 on the 3,202-volume state, 1.213 × 10¹⁵ N m against a
1.284 × 10¹⁵ N m allowance.

The split preserves the physical density and phase inventory on both
sides of the selected interface. Consequently, the global shape error,
four-shell profile discrepancy and relative scale of the seed pressure
signal remain those of the initial mesh. This study covers CPU
measurements on macOS arm64. The Windows build and in-game presentation
are outside these measurements.
