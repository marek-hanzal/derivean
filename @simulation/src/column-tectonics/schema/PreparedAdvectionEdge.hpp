#pragma once

#include "vector/schema/Vector3Double.hpp"

#include <cstdint>

namespace derivean::simulation::columnTectonics {

// Per-edge advection geometry precomputed ONCE per tectonic step (velocity is constant across all CFL substeps).
struct PreparedAdvectionEdge {
    std::uint32_t upwindCellIndex = 0U;
    std::uint32_t downwindCellIndex = 0U;
    double sweptAreaSquareMeters = 0.0;
    double riftRetention = 1.0;
    core::Vector3Double scaledUpwindTangent; // centerDistanceMeters * outwardTangentFromUpwind
};

} // namespace derivean::simulation::columnTectonics
