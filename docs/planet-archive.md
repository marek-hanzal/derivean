# Planet archive

The archive stores the committed [S01 inventory](matter.md), its [S03 clock and continuation](intervals.md#physical-time-of-a-sample), and its initial configuration. Geometry, layer references, integrated matter and local field coefficients follow the actual S01 point order. The initial resolution remains provenance independently of the current number of points.

For the [moving production graph](motion-archive.md), the layer records material origin. The four corners describe the current tetrahedron in stored corner order. Its momentum integral and up to three momentum-density gradients determine the velocity field. Internal energy excludes kinetic and gravitational energy. Contacts, acceleration and the index are recoverable from the same boundary. Previous interval work is diagnostic.

The engine selects the graph when it opens an archive. Gameplay uses identity `0x54454E414C505244` and physics version 3. Motion changes the laws and derived fields while retaining the v2 binary layout. The reader rejects other physics versions before decoding the body. Its continuation is `std::monostate`, encoded with length zero. Other graph owners pass their own identity and version and supply the codec and validation for their continuation, including any independently stored physical connections or process state. The gameplay reader requires the exact gameplay identity and version.

## Binary layout version 2

Fields occur in table order. Unsigned integers use little-endian bytes of the stated width. Physical scalars store the original bits of a finite IEEE 754 binary64, encoded as a little-endian unsigned 64-bit integer. The format uses no struct padding or native container layout. The complete file is limited to 64 MiB.

| Record | Contents |
| --- | --- |
| Envelope | Eight ASCII bytes `DeRivean`, format version (32-bit), physics graph identity (64-bit), physics graph version (32-bit), payload length in bytes (32-bit). |
| Metadata | Originating run identity (64-bit), seed (64-bit), initialization algorithm version (32-bit), initial surface refinement (32-bit), dimensionless initial mixing amplitude (binary64, [0, 1]). |
| Clock | Time mode byte (0 Deep Time, 1 Day Time), confirmed step `k` (64-bit), total steps `N` (64-bit), exact elapsed seconds. |
| Matter header | Revision (64-bit), point count (32-bit), total component count (32-bit), continuation length in bytes (32-bit), total gradient count (32-bit). |
| Points | For every point in S01 order, its layer, component count and gradient count (32-bit each), four XYZ corners in metres, internal energy in joules, and XYZ momentum in kg·m/s. The fixed record occupies 140 bytes. |
| Components | For every point, its consecutive components in ascending key order. Each entry is a 32-bit component key followed by a binary64 mass in kg. Counts rebuild the original S01 offset column. Each point has at least one component. |
| Gradients | For every point, its consecutive gradients in ascending quantity and component order. Each 29-byte entry is a quantity tag (8-bit), component key (32-bit), and XYZ derivative (three binary64 scalars). A homogeneous point has gradient count zero. |
| Continuation | Exactly the declared byte count, interpreted by the selected graph. |
| Trailer | CRC-32/ISO-HDLC over the entire preceding envelope and payload, stored as a 32-bit integer. |

The S03 rational is a nonnegative numerator and positive denominator in reduced form. Each is prefixed by a 32-bit byte count and stored in shortest little-endian magnitude form, with one zero byte for zero. The archive limit and the bytes remaining in the record bound both integer lengths. Equality of exact instants preserves the distinction between the last Deep Time boundary and the first Day Time boundary. Step zero is a valid boundary.

Gradient tags are 0 for component mass density, 1 for internal energy density, and 2, 3 and 4 for the X, Y and Z components of momentum density. The component key is a member of the point's inventory for tag 0 and zero for other quantities. The derivative uses the same fixed planet X, Y and Z axes as the point's corners, in kg/m⁴, J/m⁴ or kg/(m³·s), respectively. The [S01 affine field](matter.md) takes its intercept from the stored integral, geometry and exact tetrahedron centroid. Its reference is therefore fixed by the four corners and the graph's conventions. Counts reconstruct the sparse gradient ranges. Duplicate quantity and component references, redundant zero gradients and unused table entries are invalid.

## Validation and publication

The reader checks the envelope, dimensions, checksum, exact clock, references and S01 point values. S01 checks resolvable geometry, finite state, positive integrated mass and physically representable field traces at the extrema of each affine quantity. The mean is defined by the conserved integral of that quantity, so an archive needs no second copy of the mean. Conservation over an earlier transition requires the pre-transition sample and its fluxes. The checksum detects accidental damage.

[Gameplay recovery](planet-restoration.md) checks configuration, layer and revision relationships and rebuilds bounds, spatial entries, S04 thermodynamics, S05 mechanics, instantaneous acceleration and the surface reference from the loaded fields. Contacts in the current graph are [computed from the actual faces](spatial-contacts.md). The corners preserve fine/coarse patches and gaps, and the graph uses the same contact calculation after a load. An independent connection needs a persistence decision in its owning graph when introduced. Seed and initialization version are provenance. The run service assigns a new live identity and selects the confirmed step as the paused target. Only a complete, validated recovery can be published. Pending requests, rejected candidates, scheduling state and display resources are outside the archive.

For exact-time magnitude lengths `numeratorBytes` and `denominatorBytes`, the total is `113 + numeratorBytes + denominatorBytes + 140 * points + 12 * components + 29 * gradients + continuationBytes`. The point, component and gradient counts must account for the entire payload before table allocation. An archive that exceeds the limit is rejected.

## Extending the archive

Adding a field to the authoritative matter or clock aggregates breaks their structured bindings in the writer. Nested volume, vector, component and gradient shapes are covered by the same mechanism. At the capture boundary, the committed sample and its continuation also require an explicit persistence decision. Keep the owner responsible for choosing which retained values are stored and which can be reproduced exactly. Record physical units, reference and field order here. Update the format version for changes to its representation. Update the graph version for incompatible laws, units, references, bindings, physical parameters or continuation changes even when the binary envelope still fits. Add an independent restart comparison with a nonzero future effect for every new authority.

Playback equivalence is verified within a platform and build. The clock uses eight-bit chunk import and export from the existing Boost.Multiprecision dependency. The checksum uses the existing Boost dependency's `boost::crc_32_type`. [Boost.Multiprecision 1.92.0 source](https://github.com/boostorg/multiprecision/blob/boost-1.92.0/include/boost/multiprecision/cpp_int/import_export.hpp), [Walker, Boost.CRC 1.92.0 source](https://github.com/boostorg/crc/blob/boost-1.92.0/include/boost/crc.hpp)
