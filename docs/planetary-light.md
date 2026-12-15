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
Farhat et al. (2022), Fig. 3, find resonant evolution. The early rotation
and the longitude of any ancient day cannot be reconstructed this way.

The reference flux follows the existing secular Gough approximation,
with no pre-main-sequence evolution or short-term variability. Feulner
(2012), Eq. 1 and Fig. 1, shows why the first 0.2 billion years are
particularly uncertain in this prescription. Kopp and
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
uses 50 decimal digits, direct integration of the free spin branch,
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

## From the source to the image

The ordinary view has daylight enabled. Switching daylight off removes
the disc and the reflected term. Sections keep their own scale and palette.
Neither display mode changes the underlying source or any material state.

The [sky projection](../@render/src/sky/fn/ProjectStar.cpp) uses the camera's
right, up and forward axes. A parallel projection alone maps every celestial
direction except directly forward to infinity. For the sky only, put a
pinhole at the center of the near plane and use the focus plane as the
image plane. The focal length is half the camera depth. For a stellar
direction **s** with positive forward component, the disc center in
drawable pixels relative to the viewport center is

`f (s · right, −s · up) / (s · forward)`, where
`f = viewport height × depth / (2 × height in metres)`.

For the disc use the IAU B3 nominal photosphere radius of 695,700,000 m,
held fixed throughout the scenario. Tangency to a sphere gives an angular
radius of `asin(radius / distance)`. Project the cone as the intersection
of 128 tangent half-planes, clipping at the viewport. The circumscribed
polygon increases tangent radius by at most `sec(π/128) − 1 < 0.00031`.
The photosphere is a saturated neutral emitter. There is no model of limb
darkening, weather, scattering or an atmosphere. Directions and flux are
parallel across the entire scene, neglecting the parallax of a few
planetary radii at about one astronomical unit.

The globe's actual exposed triangles hide the background disc in the
depth pass. Near and far clips enclose all matter. In the local view the
voxel pass only covers four metres. Subtract the observer's angular view
of every exposed S01 triangle from the disc first. Rays through a
triangle are positive combinations of its three eye-to-vertex vectors.
Each pair bounds an inward half-space containing the third. The same
polygon difference used for exposed matter clips the disc at those
half-spaces. The native voxel pass then covers its own foreground.
The sky and the parallel foreground differ geometrically off axis,
especially near the edges of a wide field. Neither the equal-volume
radius nor a fixed tangent plane decides visibility. The eye is exactly
the origin of the center ray of the published local camera. If it lies
inside matter, every stellar ray encounters an exit and the disc is
hidden. An orthographic clip can still show nearby faces. On a slope
of 20° the eye two metres from the focus at an elevation of 10° is
`2 (cos(10°) tan(20°) − sin(10°))` or 0.370 m below the ground. Raising
the focus by 0.5 m clears the horizontal ray toward the downhill sky.

For direct reflection in the local view, the first S01 crossing along
the current center ray within its four-metre depth represents the patch.
If the center misses, use the displayed focus as the representative point.
A pan and a direct visit to the same projection must agree. From this
point trace the central beam toward the star on the displayed inventory.
Use the S01 face normal from the exact contact. An inward beam has
no direct incidence there. For an outward beam the true starting side
is vacuum. Ignore a possible initial exit due to rounding and block at
**any** entry, including another body within the same voxel. At an
edge or vertex lacking a unique normal, displace the origin along the
camera ray into the vacuum side by four binary64 epsilons times the
largest absolute coordinate (minimum scale one metre). This covers
coordinate rounding at ordinary angles, about 6 nm at a planetary
radius of 6400 km. It cannot resolve smaller gaps or guarantee a side
for a grazing edge contact.

The inspector reports the centre beam. A standalone orthographic
patch with no interacting local surfaces shares that test for direct
light. In this case a miss or buried focus can differ from a visible
face. With interacting surfaces, the orthographic view evaluates
[visibility per fragment](voxel-render.md#surface-visibility-and-one-diffuse-bounce)
on the exterior of points with volume in the prepared regions. It may
miss a distant blocker outside those points. Flight uses the exterior
of the displayed coverage, including off-camera surfaces, with a
[bounded candidate list](voxel-render.md#lighting-budgets-and-checks).
The globe uses incidence on exposed triangles, without cast shadows.
The eye and the surface can see different parts of a rising disc.
None of these tests integrates absorbed energy.

## Camera response

At 3206.33 K and grey emissivity 0.5 the S04 observer channels of the
emitted radiance are approximately (63928, 33039, 12488) W/(m² sr).
At step 5 of 16 the normal flux is 1015.0212 W/m². A normal grey face
reflects 161.55 W/(m² sr) per neutral channel. With a single exposure,
both the lit and unlit colors round to (168, 124, 78) in the 8-bit target.
This hides even normal incidence.

Keep the S08 emission exposure. For display, expose direct reflection
eight stops longer so that the normal reflected signal and the emitted
signal have comparable magnitudes. Apply this choice to both globe and
native voxel reflection after the surface calculation. Compute
`image = emitted + 2⁸ × reflected`, then use the existing peak response
with half-response 100,000 and sRGB encoding. Six, seven and eight
additional stops give (175, 137, 101), (180, 147, 118) and (190, 162, 140)
respectively on that face. This is a fixed dual exposure for legibility.
The combined display value has no physical use. The normal flux,
radiances, shadow decision and emission-only diagnostic stay independent
of both exposures.

The GPU `globe` suite checks the projected star, opposite directions,
emission and daylight pixels, plus partial and complete occultation by
layers beyond the local camera range. For a production comparison run
`python3 -B @app/test/planet/verify_stellar_light.py .out/app/derivean .out/stellar-window --fullscreen`
on macOS with a fresh output directory. The test addresses its own
window and isolated archive slots. It compares retained physical bytes
before and after visits, restoration, the next boundary and a no-video
run with a split jump. Use `--headless` for offscreen captures.
