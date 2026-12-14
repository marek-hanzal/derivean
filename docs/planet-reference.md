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
It measures the revision 1 publication at step 0, with elapsed time exactly
zero. No mechanical step, source, flux, external force or work occurs.
The [S07 input](initial-planet.md) is 5.0763445 × 10²⁴ kg total, 30% Fe and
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

At each publication, sum occupied volume, Fe and Mg₂SiO₄ mass and internal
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

The elapsed and process CPU timings cover the initializer call, excluding
reference construction and the measurement passes. Report S01 field and
index allocated bytes, and counted thermal and gravity payload bytes. The
latter include material phase entries, S05 per-volume mechanics and
gravity masses, excluding spare capacity. macOS `time -l` measures peak
resident bytes across the complete process, including the reference and the
retained S06/S07 control. There is no separate per-case process peak.
