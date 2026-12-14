# Planet archive

The archive carries one committed [S01 inventory](matter.md) and its [S03 clock and continuation](intervals.md#physical-time-of-a-sample). The engine selects the graph when it opens an archive. The current gameplay graph uses identity `0x54454E414C505244` and physics version 1. Its continuation is `std::monostate`, encoded with length zero. Other graph owners pass their own identity and version and supply the codec and validation for their continuation. The gameplay reader requires the exact gameplay identity and version.

## Binary layout version 1

Fields occur in table order. Unsigned integers use little-endian bytes of the stated width. Physical scalars store the original bits of a finite IEEE 754 binary64, encoded as a little-endian unsigned 64-bit integer. The format uses no struct padding or native container layout. The complete file is limited to 64 MiB.

| Record | Contents |
| --- | --- |
| Envelope | Eight ASCII bytes `DeRivean`, format version (32-bit), physics graph identity (64-bit), physics graph version (32-bit), payload length in bytes (32-bit). |
| Metadata | Originating run identity (64-bit), seed (64-bit), initialization algorithm version (32-bit), surface refinement (32-bit). |
| Clock | Time mode byte (0 Deep Time, 1 Day Time), confirmed step `k` (64-bit), total steps `N` (64-bit), exact elapsed seconds. |
| Matter header | Revision (64-bit), point count (32-bit), total component count (32-bit), continuation length in bytes (32-bit). |
| Points | For every point in S01 order, its layer and component count (32-bit each), four XYZ corners in metres, internal energy in joules, and XYZ momentum in kg·m/s. The fixed record occupies 136 bytes. |
| Components | For every point, its consecutive components in ascending key order. Each entry is a 32-bit component key followed by a binary64 mass in kg. Counts rebuild the original S01 offset column. |
| Continuation | Exactly the declared byte count, interpreted by the selected graph. |
| Trailer | CRC-32/ISO-HDLC over the entire preceding envelope and payload, stored as a 32-bit integer. |

The S03 rational is a nonnegative numerator and positive denominator in reduced form. Each is prefixed by a 32-bit byte count and stored in shortest little-endian magnitude form, with one zero byte for zero. The archive limit and the bytes remaining in the record bound both integer lengths. Equality of exact instants preserves the distinction between the last Deep Time boundary and the first Day Time boundary. Step zero is a valid boundary.

Coordinates, momentum and the internal energy reference have the conventions defined by S01 for this graph. The common per-component reference belongs to the material laws selected by the graph. Gaps follow from the geometry. A load retains the source revision, refinement and layer order. The run service assigns a new live identity and selects the confirmed step as the paused target.

The reader checks the envelope, dimensions, checksum, exact clock, component ranges and S01 point values. Gameplay recovery additionally checks the supported grid, layer and revision relationships and rebuilds bounds, spatial entries, S04 thermodynamics, S05 mechanics and surface reference from the loaded fields. Seed and initialization version are provenance. Only a complete, validated recovery can be published. Pending requests, rejected candidates, scheduling state and display resources are outside the archive.

## Extending the archive

Adding a field to the authoritative matter or clock aggregates breaks their structured bindings in the writer. Nested volume, vector and component shapes are covered by the same mechanism. At the capture boundary, the committed sample and its continuation also require an explicit persistence decision. Keep the owner responsible for choosing which retained values are stored and which can be reproduced exactly. Record physical units, reference and field order here. Update the format version for changes to its representation. Update the graph version for incompatible laws, units, references, bindings, physical parameters or continuation changes even when the binary envelope still fits. Add an independent restart comparison with a nonzero future effect for every new authority.

Format 1 and the exact selected graph version are required. The checksum detects accidental damage. Playback equivalence is verified within a platform and build.

The clock uses eight-bit chunk import and export from the existing Boost.Multiprecision dependency. The checksum uses the existing Boost dependency's `boost::crc_32_type`. [Boost.Multiprecision 1.92.0 source](https://github.com/boostorg/multiprecision/blob/boost-1.92.0/include/boost/multiprecision/cpp_int/import_export.hpp), [Walker, Boost.CRC 1.92.0 source](https://github.com/boostorg/crc/blob/boost-1.92.0/include/boost/crc.hpp)
