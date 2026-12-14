# Spatial matter and existing consumers

The [spatial read contract](spatial-accuracy.md#common-read-contract) retains the committed S01 fields and distinguishes owner inventory, a local sample and an integrated result. Owner totals remain valid for the whole tetrahedron. Inside it, component, energy and momentum densities can vary at the same totals. A geometric intersection fraction determines occupied volume. It only scales a conserved quantity when that quantity has uniform density within the source.

| Existing consumer | Supported input |
| --- | --- |
| S04 equilibrium and occupied thermal display | Uniform component and internal energy densities per tetrahedron. The equilibrium inversion takes component masses, geometric volume and internal energy. A momentum gradient alone does not affect that calculation. The occupied thermal view keeps the exact source fields. |
| S05 Newtonian gravity and the height reference | Uniform mass density per tetrahedron. Component mass gradients require new evaluation of the field and the mass moment. The current checks require each component gradient to be absent as proof of uniform total density. Energy and momentum gradients alone are compatible. |
| S03 execution, S08 mixing and gameplay publication | Homogeneous fields per tetrahedron. S03 rejects a varying base before taking a lease and a varying candidate before accepting its interval. The S08 initial exchange assumes matter at rest within each tetrahedron. Zero total momentum alone cannot establish that condition. |
| S09a save and restore | Version 1 stores tetrahedron extents and extensive fields. Encoding rejects spatial gradients before serialization. Existing shape, clock and source checks still apply to production archives. |
| S09b geometry and collision | Local occupancy, interface area and collision use the occupied tetrahedra and the existing voxel projection rule. Gradients at identical support leave those results and the geometric contribution fraction unchanged. The retained geometry identifies its source so that composition, energy and optical queries can apply their own compatibility checks. |
| S09b composition and game views | The diagnostic material palette needs uniform component densities. The production inspector and per-point field projection require homogeneous fields. Their current thermodynamic, gravity and palette results are tied to the exact source. |

An index rebuild retains the same immutable field object. An independently committed inventory can have the same revision, extents and totals. Cached columns and projection objects still need the source object expected by the consumer. Rebinding verified S05 mechanics between homogeneous revisions additionally checks the ordered binary64 masses and corners.

The separate spatial-accuracy target checks the same-revision cases using an iron tetrahedron of volume 1/6 m³ and equal extensive fields. Mass, energy and momentum vary independently. The density gradient changes the local density by −2 kg/m³ at `(0.125, 0.125, 0.125) m`. The control also checks archive round-trip, preserved geometry and refusal of a gradient introduced during an execution attempt.
