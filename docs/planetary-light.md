# The stellar source of a committed planet

## Time, identity and axes

[Evaluate](../@engine/src/planetary-light/fn/Evaluate.cpp) accepts the
[revision](../@engine/src/planet-run/schema/Revision.hpp) of the inventory
being shown. Its result pairs that same run identity, matter revision and
exact S03 sample time with a unit direction from the mass center toward
the star, center distance in metres and unattenuated normal irradiance in
W/m². The caller retains the immutable snapshot. The local view can still
be showing an older completed snapshot while its replacement is pending.
Use that older clock for all of its pixels and local readings.

The epoch is the nearest binary64 value of the exact elapsed seconds. The
local seconds are the signed residual after subtracting that epoch **as a
rational**. At the generation boundary the spacing of epochs is 32 s. The
absolute rounding error of a residual of magnitude at most 16 s is at
most 2 × 10⁻¹⁵ s. Neither the speed of rendering nor the number of earlier
queries enters this calculation. A restored run gets a new identity but
uses its original exact time. An absent planet supplies no sample.

For an instant within a physical interval, pass its exact seconds since
origin to `evaluateAt`. It returns only the source. It neither publishes
a boundary nor integrates an energy transfer. Entering Day Time changes
only the mode at the same instant.

[Reference astronomy](architecture.md#earthsun-motion) uses +Y north and
−Z east at the prime meridian. [Planet longitude](planet-view.md#camera-cut-and-cursor)
increases toward +Y and latitude toward +Z. Apply the proper rotation
`(X, Y, Z) → (X, −Z, Y)` exactly once. This preserves handedness. The
solar hour angle has already included the prescribed spin. No matter
coordinates, momenta or mechanical energies rotate here. A future
mechanical orientation must replace that spin in the common source.

## Scenario limits

All seeds use the same [scenario](../@simulation/src/astronomy/fn/MakeInitialOrbitConfiguration.hpp)
in this simulation version. Its epoch zero starts Deep Time. At
4,568,000,000 Julian years its true solar longitude is the December
solstice and the orbital elements have the La2004 reference epoch.
The [astronomy credits](credits.md#planetary-astronomy-tidal-spin-evolution--insolation)
give the sources, units and data files. Laskar et al. (2004), Figs. 20–22,
show loss of phase agreement near 40 Myr and sensitivity to tidal
dissipation. Use the existing −40 to +20 Myr window around the solstice,
holding the nearest ellipse and tilt outside it while phase advances.
The constant tropical period, the prescribed smooth tidal history and
the mapping of a solstice to the reference epoch are scenario choices.
Farhat et al. (2022), Fig. 2, find resonant evolution. The early rotation
and the longitude of any ancient day cannot be reconstructed this way.

The reference flux follows the existing secular Gough approximation,
with no pre-main-sequence evolution or short-term variability. Kopp and
Lean (2011), paragraph 28, give 1360.8 ± 0.5 W/m² at solar minimum.
The adopted 1361 W/m² at one astronomical unit is also the IAU 2015 B3
nominal value. Apply the inverse-square factor once, following SORCE
§3.1.5, Eq. 3.1.5A. Irradiance at origin before the distance correction
is 1361 / 1.4 W/m². The prescribed evolution beyond the solstice is an
extrapolation. The scenario has no directional prediction for a real
planet billions of years from that epoch.

## Numerical checks

Run `mise run test-engine` or, after building, use
`.out/engine/derivean-engine-tests --planet-controls`.
[The independent calculation](../@engine/test/planetary-light/ReferenceLight.cpp)
uses 113-bit arithmetic, direct integration of the free spin branch,
a true-anomaly half-angle anchor, fixed-point Kepler iteration and
Cartesian rotations. It uses the two published IMCCE rows for the held
ellipse and the solstice. Sixteen iterations reduce the initial orbital
error by a factor at most 0.027¹⁶. Holding the solstice elements for
1/128 s changes them by less than 10⁻¹² of a 1000-year table increment.
The 2 × 10⁻¹² direction budget includes binary64 trigonometry and phase
reduction after about 10¹³ radians at double-word precision. The 0.02 m
distance budget is about 1.4 × 10⁻¹³ relative and the 5 × 10⁻¹⁰ W/m²
budget allows twice this relative error in inverse-square dilution plus
roundoff. Identical physical instants require identical numerical light
values across observations and restoration. These numerical tolerances
do not describe astronomical uncertainty.
