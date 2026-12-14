# Globe and section rendering

## One displayed sample

[Desktop and headless rendering](architecture.md#frame-ownership) call
[`prepareGlobe`](../@render/src/globe/fn/DrawGlobe.cpp) with the source and
[CPU projection](planet-view.md) of the same retained sample. A different
S01 inventory fails even if the revision number matches. The viewport in
drawable pixels sets the camera aspect ratio, GPU viewport and scissor.
The same rectangle maps pointer input and screenshot coordinates. The
[opaque pass](../@render/src/opaque/fn/DrawOpaqueSurfaces.cpp) draws into
the cleared color target before the HUD. The device owns the D32 attachment
and resizes it to the full target. The nearest projected surface wins.

The [CPU marker](../@engine/src/planet-view/fn/Project.cpp) is absent when
the selected site is hidden or outside the view. Its open ring uses display
density for size and leaves the measured pixel visible. The inspector
reports signed [height in metres](surface-height.md) relative to the
equal-volume sphere about the center of mass. Neither that radius nor
the sign of the reading clips the geometry.

## Exposed matter

Each tetrahedron supplies its own S04 temperature and planar faces.
[Boundary extraction](../@render/src/section/fn/ThermalBoundary.cpp)
removes shared faces before projection. Rasterizing every internal face
can expose a buried volume near a shared edge when projected positions
and depths round on the GPU. Matching canonical S01 corner triples cancel
in pairs because material interiors cannot overlap. For differently tiled
interfaces, test opposite faces for exact coplanarity with the
[S01 orientation predicate](matter.md#precision-and-reproducibility).
Project the opposite triangle's edges into the first face's barycentric
plane. Subtract the covered part with [S01 polygon clipping](../@world/src/matter-section/fn/SectionClipping.hpp).
Triangulate the remaining polygons with their original material and
normal. A positive gap leaves two boundaries. The camera can still hide
one of them. The clipped coordinates use binary64 and the submitted
clip positions use binary32. A single pixel cannot resolve every thin gap
or shared edge. Use the CPU ray for numerical measurements.

[Surface emission](thermal-rendering.md#visible-radiance) and exposure
follow the [S08 comparison](seeded-display.md#what-the-colors-measure).
The grey emissivity is 0.5. The strongest channel has half response at
100,000 W/(m² sr). Daylight adds the fixed test light from −X at
600,000 W/m² per channel at normal incidence. Switching it off leaves
only thermal emission. Both are display assumptions. The lamp omits
cast shadows, interreflection and specular reflections. Neither view
transfers energy. Similar exposed temperatures can quantize to a
uniform color across a faceted body.

The desktop retains the prepared triangles for an unchanged frame.
On rotation or resize it reuses boundary triangles by S01 field identity
and blackbody radiances by field identity and exact occupied temperatures.
Each new projected surface uses the current camera and lighting. The GPU
upload belongs to one command buffer.

## Sections and scale

[Field projection](../@render/src/section/fn/ProjectSection.cpp) draws
only the occupied polygons of the requested S01 section. The point
index selects a single value from the CPU projection. Vacuum contributes
no triangles. A missing value for a visible patch fails projection.
Zero uses its ordinary color. Each field uses the same fixed
[range and units](../@engine/src/planet-view/fn/PointValues.cpp) across
cameras, seeds and steps. The HUD samples the renderer's `sectionColor`
along a linear numeric scale. Palette endpoints saturate outside the
range. The inspector retains the numerical value.

Iron uses the S08 blue, ivory and red palette with square-root emphasis
around 30 mass %. The other fields use the S08 pressure palette with
linear interpolation from purple through teal to yellow. Daylight and
surface exposure have no effect on a diagnostic section.

## Reproduction

Build the separate GPU binary with `mise run test-gpu`. Run individual
checks from the repository root.

| Command | Evidence |
| --- | --- |
| `.out/app/derivean-gpu-tests --only globe` | [Emission, daylight, opposite view, zoom, depth order, field identity, HiDPI selection and scale](../@app/test/globe/GlobeTests.cpp) |
| `.out/app/derivean-gpu-tests --only globe-occlusion` | [Hidden heat, crossing diagonals, partial contact and a gap of one binary64 spacing](../@app/test/globe/OcclusionTests.cpp) |
| `.out/app/derivean-gpu-tests --only dry-basin` | [Common camera, surface selection, inspection and section through dry terrain](../@app/test/globe/DryBasinTests.cpp) |

The dry control uses an imposed 10,000 m sphere and optical test inputs.
Its floor, slope and rim at X = 0, 1200 and 2400 m, Y = 0, have signed
heights −1200, 0 and +300 m. All three boundary hits have depth zero.
At (0, 0, 9400) m, the height is −600 m in vacuum. Increasing the
measuring radius by 200 m gives −1400, −200 and +100 m. The surface
hits retain identical positions and material owners. The captured
globe and cut must each agree byte for byte with their own control.

### Occlusion and preparation cost

The four-shell optical control changes only buried temperatures to 7000 K.
Compare every pixel at 721 × 721 for 16 directions
(cos θ, sin θ, 0.17), θ = iπ/16 for i from 0 to 15, with +Z up and
daylight disabled. Before filtering, the regression failed at row 671
on Metal. With filtering all pixels agree. For the two touching blocks
the projected areas must be exactly 1 and 1.5 m² at shifts 0 and 0.5 m.
Separating the blocks by one representable spacing restores 2 m² of
submitted front-facing area. The near block still hides the far one.

A separate local measurement used release macOS arm64, Metal, seed 42,
four shells, step 0 of 8. Compare the renderer at `9d20b4f8` and
`f91fce14` with the same S08 camera span of 13,715 km. For the hidden
heat comparison, count a point as exposed if it owns any unpaired face
of the [conforming shell mesh](hydrostatic-geometry.md#partition).
Change only a copy of the remaining temperatures. The pixel columns
below give differences out of 8,317,456 per grid. Each grid has its own
control.

| Volumes | Changed pixels before → after | First CPU preparation ms | Cached rotation median ms | Vertex upload bytes | Process peak MB |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 800 | 29 → 0 | 0.431 → 0.625 | 0.1363 → 0.0023 | 132048 → 3360 | 86.52 → 84.43 |
| 3200 | 58 → 0 | 1.683 → 2.437 | 0.5523 → 0.0107 | 532896 → 13440 | 100.04 → 95.14 |

Time `prepareGlobe` at 211 × 211 with daylight on. The first call
looks from (−3, −4, 0) and includes boundary construction. Rotate over
181 equally spaced longitudes from 0 to π at latitude zero with the
same cache. The timings exclude initialization, CPU queries, submission
and readback. Peak resident memory covers the whole measurement process
including initialization and image comparisons. The candidate search
can be quadratic in the number of unpaired faces. Larger fragmented
worlds and Windows graphics remain unmeasured.

The [seeded comparison](seeded-display.md#reproduce-both-resolutions)
at 800 volumes produced identical PNG bytes before and after the
boundary change. A 1440 × 900 headless run at `728f918b` also returned
(168, 124, 78) without the lamp and (204, 185, 170) with it at point
607, selected at (0.39, 0.42) in the initial viewport. At 2,200,000 m
depth, section angle 0.36 rad, the iron and pressure views both retained
point 367. After advancing to step 5 the screenshot and query agreed
on the selected location, revision 6 and age 2,855,000,000 Julian years.
