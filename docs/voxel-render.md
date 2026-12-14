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

The incident light uses the globe's white directional irradiance and camera
response. Rescale the light direction by its largest absolute component
before forming a unit vector. For unit outward normal **n**, unit light
direction **l**, and unit camera direction **v**, let `c = max(0, n · l)`, `k` be the material gloss,
`D` be its base reflectance and `r` be its roughness. The normalized modified
Phong terms from the [optical credits](credits.md#native-voxel-materials) are
`(1−k) D / π` and `k (e+2)/(2π) max(0, reflect(−l, n) · v)^e`. The latter
term is used on the outward side. The display mapping `e = 1 + 127(1−r)²`
sets the width of the highlight. Coefficients stay inside the model's
unit reflectance budget. The surface approximation uses one directional
light, with no transport between faces.

The shader multiplies the reflected term by irradiance and `c` and adds the
signed emitted radiance from S04. Irradiance zero leaves the emission intact
on every outward face. The same [thermal display
response](thermal-rendering.md#emissivity-illumination-and-exposure) clips
negative channels after the addition, maps positive radiance using the
peak-channel exposure, and encodes sRGB into the ordinary UNORM target.
None of these operations writes to material state.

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
flight camera and its drawable rectangle. The native-only entry point also
works without distant data. Perspective rays use the camera's right, up and
forward vectors. At positive forward distance `d`, the clip divisor is `d`.
The vertical scale is the reciprocal of the half-angle tangent. Multiply by
the viewport height divided by its width for the horizontal scale. The
rectangle's top left is applied by the viewport and scissor, once.

For near and far distances `n` and `f`, the only affine clip numerator
that maps the near plane to 1 and the far plane to 0 is
`n(f − d)/(f − n)`. Both passes clear D32 to zero and keep greater or
equal depth. This uses the distribution of floating-point depth described
by Nathan Reed in [Visualizing Depth Precision](https://developer.nvidia.com/blog/visualizing-depth-precision/).
For an interior normal binary32 depth, a relative storage error of at most
2⁻²⁴ translates to approximately `d × (1 − d/f) × 2⁻²⁴` metres to first
order. At 8192 m this contribution is below 0.49 mm. Vertex arithmetic,
raster coverage and the physical accuracy of S01 are separate errors.
The perspective fragment shader evaluates the specular direction at the
actual surface point. Both flight passes use the S09b radiance response.

### Exterior precision and reuse

Each visible exterior region supplies true 3D triangles, with outward
normals and a point binding into the matching S04 column. The material of
one point uses the same component ranking as a single exposed voxel patch.
An instance takes 80 bytes including its three regional corners and two
material texels. The camera translation subtracts the working origin in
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
source interface.

[FlightResources](../@render/src/voxel-render/service/FlightResources.cpp)
retains just the latest selected products. Reuse an immutable region only
when the coverage builder retained its identity, including geometry, point
bindings and optical inputs. Clipped buffers also depend on eye, basis,
frustum and viewport. A change to light alone only affects uniforms.
The resident payload limit is 256 MiB and the exterior has at most 16384
region buffers. The optional second D32 and the native payload count
against this limit. The device's existing primary D32, transfer staging
and driver allocations are additional. During replacement, old and new
sets can coexist and SDL may defer resource release until queued draws
finish. An error stops submission of the replacement as a complete frame.

### Coverage at a native boundary

Draw the complete selected exterior first, including internal passages and
disconnected volumes. Preserve its depth. Native faces use a second
reversed D32 for their own ordering. A point-sampled comparison against
the exterior rejects a native fragment when the nearest true surface
along that ray is more than one voxel diagonal in front of it. Compare
at the same physical pixel by multiplying the fragment's drawable position
by the reciprocal target dimensions. Leave both actual depths unchanged.
The allowance comes from the one-way [native face bound](voxel-grid.md#geometric-error).
It is a display rule limiting the tolerated axial disagreement along a
ray. The bound proves proximity to some interface, and does not guarantee
a matching intersection along a grazing ray. At such a disagreement the
foreground exterior can remain visible. Pixels with no native fragment
retain their true exterior, including subvoxel details. The renderer never
extends an edge, caps a hole or advances a time sample.
