# Local voxel view

[The camera](../@engine/src/voxel-view/fn/VoxelView.hpp) opens at an actual S09
surface point. A selected occupied point in a section resolves its local surface
through the same S09 zero-depth query. The application retains the entire
globe or section view while the local camera is active. The anchor stays at its
selected planet XYZ between frames. The view and its floating origin are
derived data. Opening, panning and closing the camera leave the physical world
and clock alone.

The orthographic view orbits the focus in a basis fixed at the selected site.
Screen right at zero azimuth starts at planet +X projected onto the tangent
plane. Where the absolute X component of the radial unit vector exceeds
1/√2, use +Y as the tangent reference. Near either Z pole this gives a
stable basis without a longitude. Azimuth turns around the radial
direction. Elevation goes from directly below
to directly above, and zero shows the site from the side. Pan moves the focus
in metres along the current camera right and up. Zoom changes the span of the
longer viewport side between 0.25 and 4 m. The initial span is 2 m and the
initial elevation is 60°. The shorter side has the same physical
pixel scale. Draw and query use a 4 m deep volume centered on the focus. The
local view uses the native 0.125 m grid for its entire range.

The projection origin is a working translation in planet XYZ. By default it
is the lower corner in each axis of the metre containing the focus. Rebase points
in double precision before forming clip coordinates. The renderer uses clip
X and Y in [−1, 1] with +Y up, and depth in [0, 1] increasing away from the
camera. Pick rays start on the near plane and stop at the far plane. The pixel
origin is top left. Sample pixel centers with ((column + 0.5) / width,
(row + 0.5) / height). Use the exact projection and viewport of the submitted
image for picks. The finite ray goes to the same [Jolt collision snapshot](voxel-collision.md)
published alongside the image geometry. The first face it intersects supplies
the native voxel identity and contact. A missing snapshot returns unavailable.
A separate support query determines whether matter can bear load.

In a side view, the near and far planes can leave a visible upper or lower
edge where exposed voxel faces continue beyond the viewing volume. Those
edges mark the camera's limits, and a pick can only hit an actual exposed
voxel face along the finite ray segment, including at either endpoint.

Supply the conservative axis-aligned bounds of the viewing volume to the
region stream. Native geometry and selection share that volume. Region
generation must also read the neighboring cells needed to decide whether
faces at a region boundary are exposed.
