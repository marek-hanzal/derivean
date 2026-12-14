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

Removing the insertion in the private incidence table allows the same check
on earlier splits. A missing or ambiguous match fails. Only the original
saved children enter S01, including the overlap check. This check relies on
the shared vertex and ordered bisection contract. Arbitrary remeshing,
erasing corners or retaining separate connections after topological
separation would need an explicit representation. Neither the checksum nor
a single geometry proves that the entire preceding history was simulated.

## Controls and limits

[CheckRestoredAmplitude](../@engine/test/planet-restoration/CheckRestoredAmplitude.cpp)
moves 1/4096 of each component and the internal energy of owner 199 to
owner 100 on a 200-owner test geometry. Both have the same composition
and different layers of origin. The test starts at k = 0 with zero mixing
amplitude and unchanged global stocks. It requires different pressures
from the respective neighbors, exact S04 energies and S05 masses, and
byte-identical recapture after normalizing the run identity. The next
10 s interval must commit. On d60a1077 the former fixed layer check rejected
this input because layer 2 held 1.5070552652 × 10²⁴ kg while the radial
sampling rule predicted 1.5070397734 × 10²⁴ kg. The control tests the
persistence contract independently of the S07 solver.

[CheckRestoredPlanet](../@engine/test/planet-restoration/CheckRestoredPlanet.cpp)
constructs a separate recovery input with two successive five-owner edge
splits, giving 210 tetrahedra from 200. It shifts each new vertex 0.125 m
along X and stretches X by 1 + 2⁻¹⁴. A prescribed velocity x × 2⁻²⁰ s⁻¹
sets each mean momentum and three diagonal derivatives independently of
the motion integrator. The test compares the recaptured bytes after changing
only the expected run identity. Controls with a missing child, moved corner,
wrong layer or fraction, nonrepresentable motion integral or unsupported
thermal gradient must fail even with a recomputed checksum. At k = 0 the
same stretch, opposing impulses and affine momentum are rejected separately.

On c6c27ce5 the previous graph rejected all three isolated changes at k = 5
in a quiet seed 42, 200-owner, N = 16 archive. With a fresh checksum, the
X stretch reported extra radial boundaries, opposite X impulses of ±10²⁰
kg·m/s at points 0 and 1 violated local rest, and a single X derivative of
momentum density of 10⁻⁵ kg/(m³·s) was unsupported. The moving graph checks
the actual fields at positive time. The old graph remains incompatible.

Run the [independent process check](planet-restart.md) for a physical next
interval. The constructed input above tests representation and validation.
It supplies no calibration or validation data for the physical law.
