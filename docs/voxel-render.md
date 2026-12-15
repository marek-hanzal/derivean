# Local voxel rendering

[The native terrain pass](../@render/src/voxel-render/fn/DrawVoxelTerrain.hpp)
draws the complete, disjoint [voxel regions](voxel-grid.md) from a presented
revision. Every set face bit becomes one quad with the voxel's outward axis
normal. Both triangles cover its full 0.125 m side. The renderer consumes the
engine's actual exposure mask, including at region boundaries. The desktop
publishes terrain only after every requested region has geometry and the
regions share one completed collision snapshot. The viewport clips existing
geometry without adding caps.

The depth pass draws an exposed boundary from either direction. A finite
orthographic pick starts on the near plane, which can lie inside matter when
viewing a slope or overhang from the side. The nearest interface along that
ray can be the exit face of the foreground matter. [Jolt picking](voxel-collision.md)
accepts this back-facing hit, and the renderer retains the same boundary in
the depth test. Its outward normal and S04 appearance remain those of the
actual exposed face. The local view always draws native voxels.

The prepared mesh uses one integer origin, the componentwise minimum lower
corner of all its regions. Signed global voxel identities and the two
triangles' shared corner coordinates are independent of this origin.
Subtract global indices before converting offsets into metres. Compute the
camera focus relative to the mesh origin in binary64, then submit it with the
basis and dimensions of the [engine's orthographic projection](voxel-view.md).
The GPU forms each shared lattice corner before subtracting the camera focus.
At offsets of up to 16 m, the lattice vertices are exact in binary32, rounding
the camera-relative component costs roughly one millionth of a metre, and
D32 depth quantization near the far plane is about 0.24 μm over 4 m. These
figures describe display precision. The [voxel projection](voxel-grid.md)
sets the error relative to the underlying matter boundary.

## Material and lighting

[Material selection](voxel-material.md) runs once per exposed voxel using its
whole exposed boundary and the S04 column associated with the same S01 fields.
All its face instances address the same pair of texels. The RGBA32F atlas
contains the exact selected linear reflectance, roughness, signed S04 emission
and gloss values. Nearest sampling at texel centers keeps adjacent swatches
isolated. Tiles with identical channel values and identifiers share storage
within a frame. The atlas address is local to the frame. The material
identifier remains stable and independent of atlas packing and camera order.

The terrain preparation also accepts a [direct S04 reading](../@simulation/src/thermodynamic-graph/fn/ReadThermodynamics.hpp)
from those same S01 fields. It validates the field identity, state count and
uniform component and internal energy densities before using the same mesh
and atlas path. A momentum gradient can coexist with these optical inputs.
The live planet uses the validated publication column.

The incident light uses the globe's [stellar source and camera
response](planetary-light.md). The displayed sample also supplies the
horizon at the current projection center and the sky behind the native
terrain. Rescale the light direction by its largest absolute component
before forming a unit vector. For unit outward normal **n**, unit light
direction **l**, and unit camera direction **v**, let `c = max(0, n · l)`, `k` be the material gloss,
`D` be its base reflectance and `r` be its roughness. The normalized modified
Phong terms from the [optical credits](credits.md#native-voxel-materials) are
`(1−k) D / π` and `k (e+2)/(2π) max(0, reflect(−l, n) · v)^e`. The latter
term is used on the outward side. The display mapping `e = 1 + 127(1−r)²`
sets the width of the highlight. Coefficients stay inside the model's
unit reflectance budget. The display model treats the incident bolometric
irradiance in W/m² as neutral in the three observer channels, as in the
[stellar camera response](planetary-light.md#camera-response).

### Surface visibility and one diffuse bounce

[LightSurfaces](../@render/src/terrain-light/fn/LightSurfaces.cpp) reads
the committed S01 exterior, including surfaces outside the camera frustum.
Flight uses the entire coverage underlying the displayed terrain. A
standalone voxel draw uses the exterior of points with volume in the
prepared regions. Contact subtraction still considers all other points.
Each triangle obtains its two S04 texels through the same point lookup
as the visible exterior. The native receiver keeps the material chosen
once for its whole voxel. Secondary rays intersect the physical triangles
even for a native receiver. This resolves real steps and thin occluders.
It omits mutual shadowing of the individual steps introduced by projecting
a single plane on the 0.125 m lattice. Native and exterior sample positions
can differ by the [projection error](voxel-grid.md#geometric-error).

A triangle can intercept an entering ray from the boundary only if some
boundary vertex lies in its outward half-space. Skip a supporting plane
after testing the extreme corner of each region box and then the candidate
vertices. Treat a displacement as coplanar within 16 binary64 epsilons
times its largest absolute component in metres, with a 1 m minimum scale.
This allows rounding of subtraction, normalization and a three-term dot
product. It describes a display approximation, including at a convex
surface with no interreflection. A flight publication reuses this list
only while the full set of immutable S01 and optical region identities is
unchanged. The next publication sees additions and removals, even with
a fixed eye and unchanged receiver. No old pixel, depth, shadow or
irradiance is sampled on a camera change, load or new revision.

[TerrainLight](../@render/shader/terrain-light/TerrainLight.slang)
uses the [credited rendering equation, ambient visibility and one-sided
intersection](credits.md#native-voxel-materials). The stellar ray from
each fragment follows the same unit XYZ direction as the star. An
entering intersection cancels the diffuse and specular direct terms.
There is no distance cutoff along that ray. This approximates the disc
by its centre and gives hard shadows. For local directions, retain only
the closest entering hit. This implements cosine-weighted ambient
occlusion **inside** the integral. For example, a cold foreground screen
removes the radiance from the hotter surface behind it. The screen can
itself scatter light. Vacuum contributes zero. Multiplying the resulting
indirect light by another scalar visibility would count the screen twice.
Neither visibility test attenuates self-emission.

Write `a = (1−k) D`, `E` for direct irradiance and `Lₑ` for the
signed S04 emission in W/(m² sr). Integrate the diffuse receiver over
the projected unit disc, where `dA = cos(θ) dω`. Two equal-area annuli
have midpoint squared radii 1/4 and 3/4. Use the midpoints of eight
equal angular sectors on each, fixed to the XYZ face axes. Every
direction represents 1/16 of the cosine integral divided by π. A hit
contributes the following radiance at the receiver, componentwise.

* Thermal reflection is `a_receiver w Lₑ_hit / 16`.
* Stellar reflection via the hit is
  `a_receiver w a_hit E max(0, n_hit · l) V_hit / (16 π)`.
  Compute `V_hit` with another direct shadow ray when the hit is lit.

The weight `w` is one through 0.5 m, then `1 − t² (3 − 2t)` for
`t = (distance − 0.5 m) / 0.5 m` up to 1 m, then zero. These limits
cover the nearest four voxel edges fully and taper to zero by eight.
This bounds local work and avoids a jump at the cutoff. The deterministic
quadrature can miss a small or grazing source and makes angular changes in
steps of 1/16. It models one diffuse exchange, omitting glossy indirect
paths, further scattering and distant interreflection. The optical
coefficients and local range are display assumptions. No flux or heat
is sent to simulation.

[ShadeVoxel](../@render/shader/voxel-render/ShadeVoxel.slang) adds
self-emission and thermal reflection at the thermal exposure. Only light
of stellar origin, direct and bounced, receives the stellar display gain.
Clip negative channels after the sum, apply the common peak response,
and encode sRGB once into the ordinary UNORM target. Zero irradiance
still allows thermal exchange. The separate emission-only diagnostic
disables all reflection. The globe inspector and section palettes retain
their own response.

### Lighting budgets and checks

A light triangle occupies five aligned float4 values. One 32-bit mask
bounds the local tests to 32 triangles in a 2608-byte fragment uniform,
including 48 bytes for the light, camera and material layout. No extra
render pass, depth image or texture is needed. A retained CPU light
surface holds its binary64 triangle and two optical texels. The worker
tests support planes once per changed exterior, without traversing
millions of native wall instances. The worst case can visit every
region and corner for each candidate.

[Selection](../@render/src/terrain-light/fn/SelectLightTriangles.cpp)
passes the whole list when it fits. Otherwise it checks each triangle
against the receiver bounds. Exterior draws use the region's triangle
bounds. Native groups and pages accumulate bounds of cells contributing
at least one wall while packing the existing instances. Empty parts of a
page cannot displace a blocker. A crop, camera or origin change alone
does not affect selection. Rank neighbours within 1 m by increasing
squared box gap. Independently sweep the actual bounds toward the star
and rank potential blockers by decreasing area projected across the
beam. A nearby surface can qualify in both lists. Send each triangle
only once. Reserve up to eight places for neighbours, enough for the
eight interacting triangles in the perpendicular corner control below.
Take direct blockers next, then remaining neighbours. Only then consider
blockers of a secondary ray in a sweep expanded by 1 m along each axis,
also by decreasing projected area. Break ties in source order. At zero
irradiance only the local test applies. With more than 32 relevant
triangles this per-draw approximation can miss a shadow, lose a source
or admit a contribution from behind an omitted blocker. Receiver groups
can choose different subsets if their bounds differ, for example when
other surfaces share one group or after voxel projection.

The CPU subtracts the eye or mesh origin in binary64 before narrowing
the triangle origin. Edges narrow independently. Reject a plane separation
within four binary32 epsilons times the largest absolute relative receiver
component (minimum 1 m). The guard is about 0.48 μm at 1 m, 3.91 mm at
8192 m and 4.77 m at 10,000 km. At orbital scale the local metre of
indirect exchange can be unresolved. The guard does not bound grazing
or ill-conditioned triangle intersection error.

Run `derivean-gpu-tests --only terrain-lighting`. The [control](../@app/test/flight-terrain/TerrainLighting.cpp)
observes a 1200 K iron receiver at 0.125 m above a perpendicular
0.5 m × 0.25 m shelf. Integrating `cos θ₁ cos θ₂ dA / (π r²)` over
the shelf with 256 × 128 and 512 × 256 midpoint samples gives 0.24854368
and 0.24853929. Four of sixteen projected directions hit. Their 0.25
weight changes these channel values by less than one RGB8 code. Allow
another code for rounding in the display response. Check self-emission,
a 2700 K neighbour, a 31.25 mm cold screen, grazing direct light, a
vertical beam reaching only the shelf, cropping and origin changes,
a 1 km cast shadow over a fixed 64 km² receiver, a 7.875 m blocker
behind eight nearby boxes outside the central beam and a smaller blocker
at that distance beside stacks of 16 larger plates. A diagonal stack
has two 0.875 m transverse gaps. Their combined distance exceeds 1 m.
The [crowded shadow controls](../@app/test/flight-terrain/CrowdedShadows.cpp)
also bring the blocker to 0.625 m and compare the same shadow across
exterior, native and packed page draws.
In the hot corner a single opaque plate at least 1.875 m away shadows
the entire wall. Adding 15 identical plates behind it must leave the
thermal reflection unchanged.
In the [orthographic control](../@app/test/flight-terrain/OrthographicShadow.cpp)
adding a local shelf must preserve the distant shadow. With the distant
block removed, the shelf shades only the lower wall at grazing incidence.
A roof 7.875 m above the shelf removes reflected starlight while the
thermal contribution remains. Check thermal radiance at 0° and 60° from 10,000 km. The [paired timing](../@app/test/flight-terrain/MeasureTerrainLighting.cpp)
keeps the target and geometry fixed and compares the same draw with
and without secondary surfaces. CPU recording excludes submission.
The submit-to-fence interval includes driver and queue latency.

## Submission

Each face costs one 16-byte instance. The atlas costs 32 bytes per material
pair before row padding. A single instanced draw expands them to two triangles
per face into the selected drawable viewport. The device retains the last
immutable terrain's buffer and texture, so an orbit or light change updates
uniforms without uploading either resource again. A new prepared terrain or
leaving the local mode releases the old device resources. The application
keeps ownership of frame submission and capture. Slang compiles both shaders
at build time for Metal or D3D12 and the resource table embeds them in the
executable.

## Perspective flight

[FlightPass](../@render/src/voxel-render/fn/FlightPass.cpp) uses the submitted
flight camera and its drawable rectangle. While [terrain loads](voxel-stream.md#perspective-flight),
the live camera can move beyond the prepared geometry. Draw the available
terrain from one committed snapshot. Before the first product arrives,
the desktop can present the HUD without a terrain pick.

The native-only entry point also works without distant data. Perspective
rays use the camera's right, up and forward vectors. At positive forward
distance `d`, the clip divisor is `d`.
The vertical scale is the reciprocal of the half-angle tangent. Multiply by
the viewport height divided by its width for the horizontal scale. The
rectangle's top left is applied by the viewport and scissor, once.

For near and far distances `n` and `f`, the only affine clip numerator
that maps the near plane to 1 and the far plane to 0 is
`n(f − d)/(f − n)`. Clear reversed D32 to zero. Exterior triangles and
standalone voxels use `GREATER_OR_EQUAL`. [Native walls in the composite
pass](../@render/src/voxel-render/fn/VoxelPipeline.cpp) use `GREATER` so
a tie preserves the previous crossing. This uses the floating-point depth
distribution described by Nathan Reed in [Visualizing Depth Precision](https://developer.nvidia.com/blog/visualizing-depth-precision/).
For an interior normal binary32 depth, a relative storage error of at most
2⁻²⁴ translates to approximately `d × (1 − d/f) × 2⁻²⁴` metres to first
order. At 8192 m this contribution is below 0.49 mm. Vertex arithmetic,
raster coverage and the physical accuracy of S01 are separate errors.
The perspective fragment shader evaluates the specular direction at the
actual surface point. Both flight passes use the S09b radiance response.

For the [stellar background](planetary-light.md), use the displayed
sample even when the requested revision is newer. The disc projection
takes ray slopes from the same flight basis and vertical tangent. Its
horizontal tangent is the vertical tangent times the viewport aspect
ratio. Draw the disc first, preserving its color in the terrain pass.
The prepared exterior can supply the horizon without collision data.
The local centre ray remains a single sample for the inspector.
The [orthographic light](../@app/src/planet/fn/LocalTerrainLighting.cpp)
checks its S01 crossing point identifiers against the displayed local
exterior. An inward beam at the wall can encounter a second blocker
beyond that wall. Check the subsequent entries even when the centre
itself is locally shadowed. If all blockers are represented locally,
let fragments resolve the shadow. Otherwise a blocked centre beam suppresses stellar paths
throughout this patch. This cannot represent a distant shadow boundary
crossing the patch. In flight the production light carries
unattenuated irradiance. The same [surface visibility](#surface-visibility-and-one-diffuse-bounce)
applies to native walls, pages, exterior triangles and coverage samples.

### Precision at native page corners

The 3 × 3 × 3 collision window spans 6 m per axis. The larger render
page spans 8 m. A visible corner at forward distance `d` has an anchor
offset bounded per axis by the side length plus `d × c`, where `c` is the
length of the corner ray per unit depth. With a 3456 × 2168 viewport and
62° vertical field of view, the focal length is 1804.079 px and `c` is
1.50946. The near plane is 0.015625 m. The two anchor bounds there are
6.02359 and 8.02359 m. The bounds grow with distance.

For a vector error of length at most `e < d`, the absolute projected
error on each axis is at most `hypot(focal, halfExtent) × e / (d − e)`.
This follows by subtracting the two perspective ratios and bounding the
numerator by the length of its coefficient vector. Narrowing the entire
anchor first has `e` at most √3 times half a binary32 spacing in the
respective range. At 0.125 m the resulting X/Y bounds are 0.00826/0.00696 px
and 0.01651/0.01391 px for the window and page. At the near plane these
become 0.06603/0.05563 px and 0.13206/0.11126 px.

[The native flight camera](../@render/src/voxel-render/fn/DrawVoxelTerrain.cpp)
uses the nearest 0.125 m lattice point to the eye. Both native shaders
use the same vertex calculation. Add the page offset and the corner
as exact binary32 lattice coordinates before subtracting the common eye
remainder. The grid is exact within 2²¹ m of the eye. The remainder is
at most 0.0625 m per axis with a maximum conversion error of 2⁻²⁹ m.
Its contribution to the near plane X/Y bounds is below 0.00052/0.00044 px.
These estimates isolate offset conversion from the final vector addition,
basis projection, clipping and rasterization.

### Exterior precision and reuse

Each visible exterior region supplies true 3D triangles, with outward
normals and a point binding into the matching S04 column. The material of
one point uses the same component ranking as a single exposed voxel patch.
An instance takes 84 bytes including its three regional corners, outward
normal, two material texels and a packed pair of source ordinals. The camera translation subtracts the working origin in
binary64. On a large interface close to the eye, even the regional
coordinates can lose a visible feature before that translation.

[ClipFlightRegion](../@render/src/voxel-render/fn/ClipFlightRegion.cpp)
estimates this cancellation using four binary32 epsilons times the largest
regional coordinate magnitude. Multiply by the focal length in pixels
and the maximum corner ray length per unit forward depth, then divide by
the larger of the near distance and the distance to the region box divided
by that ray length. The factor four allows for the two component roundings
and their addition. This is a conservative screening estimate, with an
eighth of a pixel reserved for cancellation. Above it, clip the original
triangle to the frustum in eye-relative binary64 before casting. Use the
[credited Sutherland and Hodgman algorithm](credits.md#geometry-and-numerical-methods)
with the inside endpoint first on shared edges and a 16-epsilon guard
band around the GPU clip planes. The resulting triangles still lie on the
source interface. In exact arithmetic six cuts add at most six vertices to
a triangle. Rounding can move previously clipped vertices to alternating
sides of a later plane. For a ring of n vertices with k outside, at most
2 × min(k, n − k) edges cross. The new ring therefore has at most
n + floor(n/2) vertices. Starting at three, six passes bound the ring by
28 vertices and the fan by 26 triangles. Reuse this scratch space across
the entire region.

[FlightResources](../@render/src/voxel-render/service/FlightResources.cpp)
retains just the latest selected products. Reuse an immutable region only
when the coverage builder retained its identity, including geometry, point
bindings and optical inputs. Clipped buffers also depend on eye, basis,
frustum and viewport. A change to light alone only affects uniforms.
The resident payload limit is 256 MiB and the exterior has at most 16384
region buffers. The native payload and all three optional attachments
count against this limit. D32 orders the second physical crossing and
the native walls. RGBA8 stores the winning wall color and R32_FLOAT
holds the signed pair of source ordinals at the first physical crossing.
The three attachments together consume 12 bytes per drawable pixel
(15,552,000 bytes at 1440 × 900, 89,911,296 bytes at 3456 × 2168).
Release all three when no native faces remain.

[FitFlightTerrain](../@render/src/voxel-render/fn/FitFlightTerrain.cpp)
uses the whole drawable size, including any pixels outside the viewport.
It counts native buffers, actual texture dimensions and exterior triangles.
When the fan bound is too large to decide, count the clipped triangles
for this projection. An over-budget native request falls back to the
same exterior, source ordinals and revision before publication. Omit
all native pages together so the window and its excluded cells cannot
diverge. A 6144 × 3840 target would need 283,115,520 bytes for the
three native attachments alone, and 7680 × 4320 would need 398,131,200.
The full stream product remains available on returning to a smaller view.

The device's existing shared primary D32, capture and presentation images,
staging uploads, samplers and driver allocation overhead are additional.
At 3456 × 2168 a single extra D32 or four-channel SDR image takes 29,970,432
bytes before alignment. The budget governs terrain payload, while device
allocation measurements include other owners.

[Selection](../@render/src/voxel-render/service/SelectFlightResources.cpp)
validates every requested buffer and the coverage plan before releasing a
previous reference. Copy the handles of reusable buffers into the next set.
Each allocation remains charged after release until completion is proven.
The required charge before allocation is the previous charge plus the
new resident bytes minus bytes retained by both sets. The previous charge
includes live resources, pending releases and any failed batch reservation.
A standalone local draw uses the same accounting for its face and atlas
storage. Retaining its exact appearance costs no new bytes. On entering
flight its release stays charged until the same queue drain as flight pages.

Release surplus handles before replacing them. On resize drop the old shared
D32 in the same interval. On a depth resize, failed allocation recovery or
a charge above 256 MiB, wait for the submitted queue to finish and reclaim
the pending releases using the [SDL backend contract](credits.md#thermal-surface-rendering).
Only the retained handles are then charged against the new publication.
Steady frames reuse the same targets. On the desktop this happens before
acquiring the draw command buffer or invalidating the submitted capture.

[FlightResources](../@render/src/voxel-render/service/FlightResources.cpp)
submits one copy pass for all new face buffers, atlases and exterior regions
before drawing. Reusing the entire set needs no upload submission.
[SDL](credits.md#thermal-surface-rendering) keeps each staging allocation alive
until the command finishes or is cancelled. The temporary payload can reach
the full upload size plus driver alignment. A failed allocation or submission
discards the partial set. The previous image, snapshot and selection stay
published until a complete retry succeeds.

[Page uploads](../@render/src/voxel-render/service/UploadFlightPages.cpp)
group newly uploaded compact pages with identical atlas dimensions and
bytes, including every ownership word. A group of 16 or more shares one
vertex buffer, atlas and sampler. Bind the byte offset for each page and
keep the original draw order, face count, camera and lighting bounds.
Smaller groups remain independently replaceable.
At the measured 852 new pages in about 550 ms on the GTX 1660 Ti, 16
separate uploads represent roughly 10 ms at the average rate.

Uploaded bytes count the shared atlas once. The reservation still charges
each page its full individual cost. Retain a shared buffer only while the
remaining pages together cover the entire allocation, including unused
ranges. Otherwise upload those pages again and retire the old allocation
under the same queue rule. Temporary CPU packing holds at most one group's
face words and one atlas at a time. The [packing check](../@app/test/flight-terrain/FlightPacking.cpp)
compares all pixels with independent full-size faces and exercises both
sides of the retention limit.

### Coverage at a native boundary

Draw the complete selected exterior first, including internal passages and
disconnected volumes. Preserve its nearest depth. With native detail present,
[FlightInterface](../@render/shader/voxel-render/FlightInterface.frag.slang)
writes the two 14-bit source ordinals in the low 28 bits of a word,
with the primary ordinal in the least significant bits. Adding
`0x38000000` and reinterpreting the result as binary32 maps every pair
into the normal finite magnitude range with bit patterns `0x38000000`
through `0x47ffffff`. Zero remains reserved for uncovered pixels.
[SDL3 texture formats](https://wiki.libsdl.org/SDL3/SDL_GPUTextureFormat)
include R32_FLOAT under both COLOR_TARGET and SAMPLER. Point sampling
preserves the bits. The [GPU transport check](../@app/test/flight-terrain/FlightDepth.cpp)
reads back the cleared value and both signs of all pairs of endpoints
0 and 16383. Entry is positive and exit negative. The sign follows the
dot product between the outward normal and the vector from eye to
fragment, independent of the backend's screen winding.

The [second pass](../@render/src/voxel-render/fn/DrawFlightTerrain.cpp)
rasterizes the same two-sided exterior triangles again.
[FlightBoundary](../@render/shader/voxel-render/FlightBoundary.frag.slang)
keeps the depth of the nearest opposite crossing. This can be the exit
of a thin sheet or an entry into another volume when the eye starts inside
matter. A repeated fragment of the first triangle still has the same
orientation, even if its interpolated depth rounds differently.

In that same pass, [recordFlightVoxels](../@render/src/voxel-render/fn/DrawVoxelTerrain.cpp)
draws the native window and each display page once.
[CompositeFlightVoxel](../@render/shader/voxel-render/CompositeFlightVoxel.frag.slang)
tests each wall against the first interface. With reversed D32,
strict `GREATER` keeps a tie with the second physical crossing on the
exterior. Among native fragments at identical D32 the first drawn wins,
including at a grazing raster edge. With no S01 crossing, the nearest
native wall wins for either direction of travel.

With an S01 crossing, discard unrelated sources before they can write
depth. The nearest wall of the first layer writes opaque RGBA8 if its
entry or exit sense matches. An opposite crossing writes zero alpha
and its actual depth. This blocks a later reentry through a rear step
of the same source, even when the ray starts inside a voxel.
[FlightResolve](../@render/shader/voxel-render/FlightResolve.frag.slang)
copies opaque winners over the current exterior before the selected
coverage crops. The depth readback uses the same alpha condition.

For each hit, require the selected optical point and the first S01
point (or its one proven neighbouring point) to belong to the same
local layer. In a multi-point cell all positive volumes must be connected by
positive-area contacts clipped to that cell. A bare edge, a connection
elsewhere or a neighbour supplying only the texture is insufficient.

[FlightInterfaces](../@render/src/voxel-render/fn/FlightInterfaces.cpp)
finds a single neighbouring point across an exact shared exterior
triangle edge, with opposite traversal, like-facing normals and a zero
orientation determinant. With no unique such point it repeats the
original point. This bounded test does not infer a path across multiple
triangles. An unproven candidate leaves S01 visible. Retained regions
are checked again when neighbouring region identities change.

No depth is displaced. The [foreground test](../@app/test/flight-terrain/FlightForeground.cpp)
checks S01 and Jolt independently at this pixel, including a detached
0.03125 m sheet in both directions and valid 0.046875 m displacements.
The [native face bound](voxel-grid.md#geometric-error) limits distance
to an interface in space. At a grazing angle a displacement of 0.062 m
in the normal direction moves a hit by 0.252 m along the ray in the
[delayed entry control](../@app/test/flight-terrain/FlightCandidate.cpp).
The same control checks a +Z step with two rays through one tetrahedron.
The first ray enters its sloped face. The other enters the opposite face
and encounters the same step 2.759375 m beyond that plane. Only the first
ray may display or select the step. The [crossing checks](../@app/test/flight-terrain/FlightCrossing.cpp)
include a ray entering a box through its front at 8.2 m from the eye.
After quantization the first native hit is through the top at 8.477889 m.
A bound along the first plane normal would incorrectly discard this
step. A shallow tetrahedron entrance has the converse failure. Measured
from near, the true entry at 0.0078125 m is followed by a native exit at
1.0765625 m and a reentry at 1.1078125 m. The exit blocks that reentry
even though both faces share one source.

Pixels without a qualifying native
fragment retain their true exterior, including subvoxel details. The renderer never
extends an edge, caps a hole or advances a time sample.

### Native detail outside the collision window

The [page builder](../@render/src/voxel-render/fn/PrepareFlightPages.cpp)
packs up to eight 4 m display tiles into one 8 m cube with its own local
origin. Negative indices use floor division. Each cube can hold at most
64³ distinct exposed cells. Each cell has one material. Its slot stores
two optical RGBA32F texels and a separate word for physical provenance.
The words grow backwards from the last atlas channel. A slot may be shared
only if both optics and provenance agree. A positive provenance word
identifies one point plus one. Zero marks an unproven layer. A negative
word addresses a length and a sorted list of zero-based point indices
behind the provenance words. Only cells with a verified local connection
need these extra channels. The scheduler accounts for them before
rounding a page to the next row. With `C = 9 × slots + extra channels`,
a nonempty page uses 4096 bytes if `C ≤ 1024` (256 RGBA32F texels) or
`8192 × ceil(C / 2048)` bytes otherwise (512 texels per row). The
maximum height is 2048 rows. The upload uses actual slot and list
counts and rejects payloads above the admitted bound.

The [admission bound](../@engine/src/terrain-surface/fn/SurfacePage.hpp)
sums the conservative number of slots across all tiles before choosing
the entire page's stride. At most 2048 slots allow a four-byte face with
three unsigned six-bit voxel offsets, a three-bit face ordinal and an
eleven-bit slot, in that order from the least significant bit. Larger
bounds use the full sixteen-byte representation. A tile sharing a single
exposure must also share one geometric owner to count as a single slot.
[FlightPacking](../@app/test/flight-terrain/FlightPacking.cpp) verifies
the same drawn pixels after explicit expansion, including native
exclusions. At six faces per source with identical optical inputs and
distinct owners, 2048 slots cost 122,880 bytes and 2049 cost 278,624 bytes.
The stream can omit unavailable tiles. Coverage still comes from the
same committed exterior.

An exposed cell belongs exclusively to the completed native window when
its index falls inside one of the window's half-open boxes. This exclusion
works through the middle of a tile. The same source, ready geometry and
collision snapshot are required for the window. Display tiles supply no
additional collision data. Cache hits still pass the entire window to
the page builder, since a page can arrive after the window.

A camera change may retain the same tile identities, exclusions and native
geometry. A new source revision has to bind its own S04 column, including on
a motionless eye and unchanged exposure mask. A page may reuse its appearance
when all tile boxes and immutable geometries, the exclusions and every
exposed point's S04 purpose, temperature, volume, component identifiers
and phase volumes agree. Otherwise repack and retain the uploaded payload
only if the page origin, ordered face instances, atlas dimensions and
texels are equal. A different run identity
discards the previous preparation. The device keeps strong references to
prepared payloads while they are selected. These payloads contain the
actual draw data and no reference to a planetary snapshot.

### Directional response of unresolved steps

A planar patch of area `A` and outward unit vector `n` projects area
`A × |nᵢ|` onto the lattice plane perpendicular to axis `i`. For an
isolated monotone staircase this counts the area of its axis-aligned
risers or treads, up to cells intersecting the patch boundary. The
projected area for viewing direction `v` has another factor `|vᵢ|`.
Use the signs of `nᵢ` for the outward face normals. Retain the orientations
facing the observed side of the interface, including rays leaving matter
when the eye is inside. For each contributing orientation, sum reflection
and emission and apply the same display transform as for a resolved
voxel up to its linear display value. Average these values using normalized
projected weights, then apply sRGB encoding once to the result. This is a display
filter. It does not change S04 emission or the light arriving at any face.
Averaging reflected radiance before the nonlinear display transform
would brighten the unlit portion of the footprint. The true S01
triangles still supply coverage and depth.

This approximation estimates the orientation mix of an unresolved
surface. It assumes equal visible fractions among the contributing
orientations. It does not resolve mutual occlusion between subpixel
steps, finite boundary-cell counts or mixed materials within a single
native cell. At a grazing silhouette these approximations can dominate.
The resolved pass retains each actual face normal and one material per
voxel. The inclined-plane control compares the area average of RGB8
over the same central 16 × 16 voxel patch. A second draw with reflection
disabled isolates coverage and emission from this directional response.

### Spatial sampling of distant matter

The [coverage planner](../@render/src/flight-coverage/fn/PlanFlightCoverage.hpp)
selects at most one rectangle per 16 × 16 drawable cell. Every
overlapping exterior buffer must fit the replay budget. For sample selection,
the [planner](../@render/src/flight-coverage/fn/ProjectCoverage.cpp) clips
triangles crossing the near plane to the frustum. A projected triangle with
positive area requests refinement if its longer axis span is at most 4 px
or its mean width (area divided by that span) is at most 1 px.
On wider triangles, the cross-section grows linearly from each tip to
the middle vertex along the longer axis. If it stays below 1 px for
more than 4 px, request just the first 16 px of that narrow section
or its full length if shorter.

After the native draw, the coverage pass
reads the wall depth and color without drawing the walls again.
The footprint of the last submitted image can request a fresh evaluation
when matter moves. Preparing a target without submitting it leaves the
footprint unchanged, even if the target has a different resolution.
A submitted map discards a pending flight proposal while retaining
the last flight footprint. Only matching projection and run identity with
nondecreasing revision can reuse that spatial support. Only view and tile
metadata survive. No previous color, depth or matter
participates in that evaluation. Areas without a complete plan keep
the current full-resolution draw.

Before drawing the exterior, [copy the current sky](../@render/src/voxel-render/fn/FlightCoverageAtlas.cpp)
under the selected rectangles. Replay overlapping exterior buffers in
the original order with the same depth coefficients, geometry, illumination
and camera. Only horizontal and vertical clip coordinates change for the crop.
Each drawable pixel receives four regularly spaced samples per axis at
offsets 1/8, 3/8, 5/8 and 7/8. Reversed D32 orders all samples, including
occluding matter. Store linear display light and signed coverage in RGBA16F.
Zero denotes a miss. [FlightNativeCoverage](../@render/shader/voxel-render/FlightNativeCoverage.frag.slang)
marks a hit positive only if it lies strictly ahead of the native depth
and represents a distinct source. Two surfaces sharing a source or a
proven direct coplanar edge count as one. A negative hit preserves the
voxel step. Without a centre boundary only depth distinguishes the two
surfaces.

[ResolveFlightCoverage](../@render/shader/voxel-render/ResolveFlightCoverage.frag.slang)
keeps all hits if there is no opaque native winner and fills misses from
the original sky. With a winner it mixes positive hits with the wall color.
Both background colors are decoded from UNORM before averaging in linear
light. A wall with no foreground samples retains its exact RGB8. The wall
depth and sky remain centre samples. Collision queries use that same ray.

The [crossing checks](../@app/test/flight-terrain/FlightCrossing.cpp)
project a 0.6 px strip across the sky and a wall at 8 m. At 4 m the
strip starts between pixel centres, then moves by 0.25 px. At 12 m it
stays behind a tilted wall. Side light distinguishes the smooth plane
from the actual step. Both face encodings must give identical images.

At 512 × 512 samples, RGBA16F and D32 use 3,145,728 bytes. A 128 × 128
four-channel background copy adds 65,536 bytes. Count all 3,211,264 bytes
against the 256 MiB budget while rectangles are active and release them
when none are active. A budget shortfall leaves the complete base draw.

### Flight image checks

Build the separate GPU runner with
`mise -C @app exec -- xmake build -j 3 derivean-gpu-tests` and run
`.out/app/derivean-gpu-tests --only flight-terrain`. Images are written to
`.out/app/voxel-terrain/`. The suite uses the production pass on a render
target and reads the RGB24 result after submission.

* The pole control splits the native window through two separated layers.
  Compare all pixels against the standalone native draw, change the working
  origin and test the open passage. Two layers 0.25 m apart at 8192 m test
  reversed depth with the draw order reversed and no incident light.
* On the seeded planet, compare five columns of the orbit and horizon
  against S01 rays. Bisect each edge 26 times. With pixel-centre coverage
  a single projected edge rounds by at most half a pixel. The extra 0.01
  pixel in the test covers raster subpixel rounding and ray bisection.
  Refined edges use the read-back fraction of occupied RGBA16F samples
  instead of counting every partially covered pixel as a whole. The
  metre error is transverse at the crossing depth. The standoff control
  also checks S01 along the viewing direction.
* On a certified inclined plane, compare the native and compact paths at
  one, two and four pixels per 0.125 m edge on approach and return. Test
  partial and total exclusion by the collision window. A separate thermal
  change keeps the same camera and exposed cells.
* At seed 42 and refinement 1, pause at 50 s after five 10 s steps.
  Enter at the equator and longitude zero with daylight disabled. Sample
  every 40th pixel starting at (20, 20) in the 2880 × 1448 flight viewport
  at entry, after 0.125 s of forward motion, looking level and looking
  down. For each raw Jolt hit, selection must agree with the presence of
  native D32 depth. Selected distances must agree within 0.0001 m.
  On the same snapshot, visit a junction where neither of two voxel
  contributors owns the first S01 crossing. At (1580, 860) the downward
  view must reject the native pick and preserve the exact S01 color.
* In [FlightPageVisibility](../@app/test/flight-terrain/FlightPageVisibility.cpp)
  compare a page in front of a Jolt contact with the same view without that
  page. The centre ray misses S01 at the silhouette and hits it in the
  oblique view. Both page formats must give identical images and the same
  D32 depth at the sampled pixel. Compare depths with standalone native
  windows at each wall. For an oblique ray, place the D32 hit on the exact
  voxel plane along its normal and reproject.
  Require the shift to be below 1/256 pixel. This supplements exact depth
  equality with one raster subpixel at eight fractional bits as the test
  tolerance, without assuming that every backend uses the same fixed point.
* Resize the same publication from 1440 × 900 to 3456 × 2234 and
  3456 × 2168. Check the charge, depth set, page reuse and a turn without
  a resize. Reject the third attachment during the return. Require exact
  RGB recovery. Check admission at 6144 × 3840 and 7680 × 4320 without
  allocating the rejected attachments. Upload the selected buffers and
  compare their windowed draw with the full exterior. In a separate
  desktop check, submit the first flight view while the terrain worker
  is blocked. A pick at the centre must be unavailable. After recovery,
  reject a repeated region and retain the prior capture, frame number
  and published planet frame.
* The moving controls provide successive committed inputs outside the game.
  Replay all 33 samples at the original resolution before drawing the
  reference at twice the viewport dimensions with the same physical
  geometry. This keeps reference resizes out of the measured sequence.
  Replay the returned geometry with the same preceding displacement, and
  separately restore a stationary view. Each matching footprint requires
  exact RGB equality. When the preceding footprints differ, a refined
  crop can replace a centre sample with a 4 × 4 mean. The
  [return check](../@app/test/flight-terrain/FlightCoverageHistory.cpp)
  requires each changed pixel to lie inside a refined rectangle in a cell
  with a departed footprint. All 16 samples must be covered. One S01 ray through
  the pixel centre must first hit the front plane at Y = 8192 m within
  10⁻⁸ m. The centre sample and the mean can straddle a quantization
  boundary, so each RGB8 channel may differ by at most one code.
  An analytic projection checks the front location, direction and
  displacement per committed sample. The motion test reports the longest
  time from the committed input through coverage construction, packing,
  drawing and image readback.
* The 64-body transfer control starts with an empty terrain cache on an
  initialized device. It separates a repeat, movement of one body and
  movement of all bodies. CPU recording time covers the production draw
  call. Draw and readback time also includes target allocation, submission,
  synchronization and download. Neither timing isolates GPU execution or
  measures swapchain presentation.

An explicit `--only flight-terrain-profile` first checks the effect of
one visible tile on an inclined plane at 145 m. The flight route uses the
asynchronous terrain stream and production passes at seed 42, refinement 1,
step 0 of 8. Start at the first exterior triangle's centroid, 1.5 m along
its outward normal, looking level. Travel along its first edge by offsets
0, 0.125, 4, 8, 4 and 0 m, repeating the path once. Look straight down
from 448 m with the projected focal length at 1×, 2× and 1×, then rise to
16,000 km. Repeat with a fresh stream at 3456 × 2168 after 1440 × 900.
Both viewports start at (0, 0) and fill their render targets.
Each new publication is packed and submitted when observed. First and
settled times include the readback and worker wait. Packing and recording
are cumulative across observed publications for that pose. The paused
repeat must match every channel without uploads or retirement waits.
Report the resident payload, the charge including deferred releases and
the number of retirement waits separately. Device and process memory
require independent measurements.
