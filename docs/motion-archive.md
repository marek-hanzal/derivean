# Continuing motion from an archive

## State and reconstruction

Physics graph 3 uses the [v2 records](planet-archive.md). At an accepted
boundary the four current corners in metres, constituent masses in kg,
internal energy in J, momentum in kg·m/s and the sparse derivatives of
momentum density in kg/(m³·s) specify each moving tetrahedron. Layer and
owner order, revision, exact S03 clock and configuration travel with them.
The component and energy densities are uniform within each owner. A zero
derivative has no record. The three entries of a nonzero derivative retain
all their binary64 bits, including signed zeros.

[ArchiveNumbers](../@engine/src/planet-archive/fn/ArchiveNumbers.hpp) uses
equal-size, trivially copyable scalars. [ISO C++ WG21 N4950 (2023),
§22.15.3, paragraphs 1–2](https://timsong-cpp.github.io/cppwp/n4950/bit.cast)
specifies the corresponding bits for this conversion. The archive uses
the binary64 representation on the supported platforms and writes integer
bytes explicitly. This makes no prediction about simulation equality
between platforms.

At position x the momentum density is the integral divided by current
volume plus the stored derivative applied to the displacement from the
tetrahedron centroid. Division by mass density yields velocity. The same
production motion evaluator reads this field after load. The [restoration
adapter](planet-restoration.md) calls it once at zero duration, retaining
the current material states, mechanics and acceleration. An accepted
interval supplies its own work and balance. No previous interval diagnostic
feeds the next physical calculation. A future graph retaining additional
physical history would require an explicit continuation codec.

## Ordered subdivisions

[Contact refinement](../@simulation/src/motion-accuracy-edge/fn/ContactRefinements.cpp)
selects all owners of one shared edge. At the moment of subdivision
[the bisection](../@world/src/material-bisection/fn/BisectMaterialVolume.cpp)
requires a representable interior point. For corner slots i < j the retained
child replaces j and the appended child replaces i. Both keep the two
unaffected corners in place. Subsequent motion can move the inserted vertex
off the previous line. Recomputing a midpoint or testing child densities
for equality at load would reject a deformed partition.

[Partition validation](../@engine/src/planet-restoration/fn/PartitionedSupports.cpp)
indexes exact corner coordinates in a private copy. It visits appended owners
from the end, looking for the shared inserted vertex. In its incident set,
the first half are retained owners and the second half are appended in the
same order. All pairs must describe the same unordered edge and leave no
intact copy among other owners. Each pair must agree on layer and component
keys. For d added owners the absolute tolerance for each mass fraction is
(8 + 2d) binary64 epsilons. This allows d generations of mass restriction on
both lineages and rounding in both compensated totals and quotients.

A transverse bisection can leave two locally valid pairings on the last
appended tetrahedron. An inserted vertex used as an endpoint of another
candidate edge has to predate that edge's split. Excluding such dependencies
must leave exactly one candidate, independent of the order of inspection.
Removing that insertion in the private incidence table allows the same check
on earlier splits. A missing or ambiguous match fails. Only the original
saved children enter S01, including the overlap check. This check relies on
the shared vertex and ordered bisection contract. Arbitrary remeshing,
erasing corners or retaining separate connections after topological
separation would need an explicit representation. Neither the checksum nor
a single geometry proves that the entire preceding history was simulated.

## Controls and limits

[CheckRestoredAmplitude](../@engine/test/planet-restoration/CheckRestoredAmplitude.cpp)
starts with a single S07 solve for 200 owners at k = 0 and zero mixing.
It compares the recovered pressure to `pressurePascalsByPoint` for every
owner using the 0.05 Pa [S07 recovery budget](../@simulation/src/hydrostatic-graph/fn/VerifyProjection.cpp).
On macOS arm64 with the three-dimensional S07 relaxation at 29f61e19 the
maximum difference was 0.00726318359375 Pa at point 131. Its expected
pressure was 102,342,137,928.87869 Pa and its restored pressure was
102,342,137,928.88596 Pa. This is the numerical inversion of S01, separate
from the bit-exact replay of a previously evaluated S04 state.

The 12 relaxation iterations gave an equal-volume radius of
6,309,824.749098039 m. The restored radius agreed exactly with the
cube root of 3 times the sum of the four occupied volumes divided by 4π.
The center was approximately (−0.176, −3.632, −0.126) μm, distinguishable
from the fixed central vertex. The test compares the restored center,
radius, layer labels and spatial layout directly with the source S07
geometry. It also requires exact S04 internal energies and S05 source
masses, the saved origin and byte-identical recapture after normalizing
the run identity. These measurements concern the initial boundary only.

A separate input exchanges equal amounts of Fe and Mg₂SiO₄ between owners
0 and 20 across two layers without changing either owner's mass. After
10 s [the subdivision check](../@engine/test/planet-restoration/CheckRestoredGeometry.cpp)
selects an edge with a common representable split among all its owners,
applies S09e, extends the layer links and round-trips that private inventory
at the same instant. On the 980a9e2e start this selected six incident owners,
taking the moving inventory from 200 to 206 tetrahedra. Transferring 1/4096 of each component from owner 199
to owner 100 in a separate subdivided control preserves both global stocks
but violates the mass shares of layers 2 and 3. This must fail.

In the same control, mutate the actual v2 bytes of the first owner's
Fe mass, Mg₂SiO₄ mass and both masses with opposite changes that preserve
the exact total. Two further copies set only the specific internal energy
to ±10¹⁸ J/kg. Each edit must first fail the original CRC. After recomputing
the CRC, the general v2 reader must recover precisely the edited values.
Production recovery must reject the first three for incorrect component
stocks and the last two for exceeding the S04 material domain. The test
repeats this for zero and nonzero mixing amplitude at k = 0 and for mixed
matter moving at k = 1 (10 s). Recapturing the retained boundary must still
give the original bytes.

[CheckRestoredPlanet](../@engine/test/planet-restoration/CheckRestoredPlanet.cpp)
constructs a separate recovery input with two successive five-owner edge
splits, giving 210 tetrahedra from 200. It shifts each new vertex 0.125 m
along X and stretches X by 1 + 2⁻¹⁴. A prescribed velocity x × 2⁻²⁰ s⁻¹
sets each mean momentum and three diagonal derivatives independently of
the motion integrator. The test compares the recaptured bytes after changing
only the expected run identity. Controls with a missing child, moved corner,
wrong layer or fraction, nonrepresentable motion integral or unsupported
thermal gradient must fail even with a recomputed checksum. At k = 0
opposing impulses and affine momentum are rejected separately.

In a connected k = 0 control, stretch X by the same factor and shift all
vertices except the central one by (128, −64, 32) m. The outer boundary
encloses the original volume times the stretch, so the equivalent radius
scales by its cube root. The central 1/64 of the mass moves by 3/4 of the
shift because one of its four corners stays fixed. The remaining mass moves
by the full shift. The expected center therefore moves by 255/256 of the
shift. For this symmetric 200-owner control the test allows 64 binary64
epsilons times the radius for coordinate and determinant rounding, centroid
averaging, compensated reductions and cube roots. Recapture must still
preserve the exact coordinates. On e76a60a3 the previous check rejected
this shape as extra radial boundaries. Moving just one copy of a shared
vertex by 0.125 m must fail. A separate control moves the entire outer
boundary to 5/8 of its original radius, preserving connectivity while
overlapping the third layer. The S01 intersection check rejects it.

[The initial layout control](../@engine/test/planet-restoration/CheckRestoredGeometry.cpp)
applies a coherent X stretch to independent 200, 800 and 3,200 tetrahedron
fixtures. Each must preserve the largest X coordinate and index capacity.
Displacing one occurrence of an outer vertex or the origin by 0.125 m must
fail separately. These cases measure connectivity and coverage only.

For a transverse split, the 200-owner control bisects the outer edge between
corners 2 and 3 of owners 151 and 181, then bisects the edge from corner 0
to the new vertex across all four children. This gives 206 owners. On
3672d735 the loader reported an ambiguous edge at owner 205. Folding the
second insertion first recovers the complete partition. Recapture must
preserve every byte after normalizing the run identity.

On c6c27ce5 the previous graph rejected all three isolated changes at k = 5
in a quiet seed 42, 200-owner, N = 16 archive. With a fresh checksum, the
X stretch reported extra radial boundaries, opposite X impulses of ±10²⁰
kg·m/s at points 0 and 1 violated local rest, and a single X derivative of
momentum density of 10⁻⁵ kg/(m³·s) was unsupported. The moving graph checks
the actual fields at positive time. The old graph remains incompatible.

Run the [independent process check](planet-restart.md) for a physical next
interval. The constructed input above tests representation and validation.
It supplies no calibration or validation data for the physical law.
