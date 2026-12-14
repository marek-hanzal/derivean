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
unit reflectance budget. The surface approximation uses one directional
light, with no transport between faces.

The shader multiplies the reflected term by visible irradiance and `c`.
The camera exposes that radiance and the signed S04 emission separately,
then combines them for display. Irradiance zero leaves the emission intact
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
