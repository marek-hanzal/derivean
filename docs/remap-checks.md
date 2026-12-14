# S09e remap controls

The [native checks](../@engine/test/spatial-accuracy/remap/RemapChecks.cpp) call
the [private material remap](material-refinement.md) directly on immutable
`MatterView` fixtures. They run in `derivean-spatial-accuracy-tests` using the
[existing build and run commands](spatial-accuracy.md#reproducing-the-controls).
The fixtures use explicit planet coordinates and material fields. Each remap
keeps the source matter revision. The caller owns the physical clock and the
publication of a new revision.

## Rotation and local balance

The edges out of the right angle are 3, 2 and 1 m. The whole tetrahedron has
volume 1 m³ and its centroid is the spin origin. The local component densities
are `3 + x` and `3 − x` kg/m³ in metre coordinates. The internal energy density
is `−8 + 4x + 2y` J/m³. The velocity is `(−2y, 2x, 0)` m/s. The translated case
moves the spin center to `(6371000, −2352000, 1590000)` m and maps local Z to
planet X by a cyclic permutation.

| Local support and angular reference origin | Volume (m³) | Component masses (kg) | Internal energy (J) | Linear momentum (kg·m/s) | Angular momentum (kg·m²/s) |
| --- | ---: | --- | ---: | --- | --- |
| Whole tetrahedron, spin center | 1 | (3, 3) | −8 | (0, 0, 0) | (0.45, 0.30, 5.85) |
| Tip at local x ≥ 0.75 m, origin (0.25, −0.25, 1) m | 1/8 | (33/64, 15/64) | −1/2 | (3/8, 27/16, 0) | (153/80, −33/80, 531/320) |

The clipped tip is independently constructed as the half-scale tetrahedron
anchored to the positive X corner. The angular reference uses the covariance
of a uniform simplex. It is the sum of the outer products of centered corners
divided by 20, from the degree-two barycentric integrals. The arm from the
requested origin to the centroid supplies the remaining angular term.
See Powell and Abel §3.3 and Peraire and Widnall L26, Eqs. 2–4 in
[geometry and numerical methods](credits.md#geometry-and-numerical-methods).

The reference kinetic energy is 5.85 J. To recover it through production point
samples, use equal weights at each owner's centroid and the four midpoints from
that centroid to its corners. For barycentric coordinate `λᵢ`, this rule gives
means `1/4`, `1/10` and `1/20` for `λᵢ`, `λᵢ²` and `λᵢλⱼ` with `i ≠ j`,
which integrates the quadratic kinetic density exactly in real arithmetic at
constant total density. The check compares the point velocities, each owner's
kinetic energy and stock, and the total. Before cancellation, linear and angular
checks use explicit bounds on the component scales in the fixture. The tolerance
is relative at 10⁻¹⁰. Identically zero momentum components of this field require
exact zero.

## Support and interfaces

| Control | Independent observations |
| --- | --- |
| S01 inclined layer | The band spans `0 ≤ x ≤ 2` and `0 ≤ y ≤ 1` m, with 0.05 m vertical thickness. Dividing three band owners to the right of x = 1 m leaves 100 kg in the full band and 25 kg in the crop from x = 0.75 to 1.25 m. At y = 0.5 m the corresponding sections have 0.10 and 0.025 m² of band. Probes 0.005 m vertically on either side of the boundaries verify the neighbouring component. |
| S01 separated lobes | Lower z = 0–0.25 m, upper z = 0.75–1 m. Splitting one owner in each lobe preserves 600 and 150 kg of the two components per lobe, the 2 and 3 MJ stores and the opposing 1500 kg·m/s momenta. A vertical ray shows four crossings. The gap volume and its middle section are empty, and each bank supplies 1 m² of exposed contact with vacuum. |
| Shifted overhang | In the z = 0 plane, the lower face has x ≥ 0, y ≥ 0 and x + 2y ≤ 4 m. The upper face is shifted 1 m along X. Each face has area 4 m². Their intersection is a triangle of area 2.25 m² and centroid (2, 0.5, 0) m. Each side retains 1.75 m² of exposed wall. The two orientations must agree on every patch area and centroid and return opposite normals. The new full sibling face preserves matching one-sided densities. A fresh crop of the tip at x ≥ 4 m integrates 1/32 m³ and 5/32 kg of the upper material. Every owner remains stationary. |

## Failure and repeat

Request both overhang owners on a 16 m index grid. Their closed footprints
intersect at the common wall. Forward, reverse and repeated selections must
produce the same field bits, owner numbers, reference entries and provenance.
Select a child through a production point read and split it again. The same
independent support and contact references apply to the next partition and after
an index-only rebuild at 0.5 m.

Set the index cap to five references. Both splits fit the owner budget and reach
index construction, which requires six references and rejects the candidate.
The retained view must still answer the original probes and contact reads with
the same entries and field identity. Split only the upper owner on that view,
then rebuild the index with a six-reference cap while retaining the original
fields. A retry of both owners must match a fresh run on that indexed view
bit for bit.

These fixtures exercise stationary support, constant-total-density rotation
and a private candidate failure. Published clock transitions, law transport
and planetary-scale cost belong to the separate execution controls.
