#pragma once

namespace derivean::simulation::columnFracture {

// Cache-aligned 32-byte active link consumed inside the hot 6-slot unrolled PCG SpMV (fits in L2 on L5/L6).
struct alignas(32) ActiveTangentMembraneLink {
    double scaledTangentSelfEast = 0.0;
    double scaledTangentSelfNorth = 0.0;
    double tangentNeighborEast = 0.0;
    double tangentNeighborNorth = 0.0;
};

} // namespace derivean::simulation::columnFracture
