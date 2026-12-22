#pragma once

#include <cstdint>

namespace derivean::simulation::columnFracture {

// Static immutable 2D-tangent link coefficients derived purely from VoronoiSphereGrid geometry.
struct StaticTangentMembraneLink {
    std::uint32_t neighborCellIndex = 0U;
    std::uint32_t edgeIndex = 0U;
    double tangentSelfEast = 0.0;
    double tangentSelfNorth = 0.0;
    double tangentNeighborEast = 0.0;
    double tangentNeighborNorth = 0.0;
};

} // namespace derivean::simulation::columnFracture
