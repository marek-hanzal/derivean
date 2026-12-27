#pragma once

#include "vector/schema/Vector3Double.hpp"

#include <cstdint>

namespace derivean::simulation::columnTectonics {

// Per-edge advection geometry precomputed ONCE per tectonic step (velocity is constant across all CFL substeps).
struct PreparedAdvectionEdge {
    std::uint32_t firstCellIndex = 0U;
    std::uint32_t secondCellIndex = 0U;
    std::uint32_t upwindCellIndex = 0U;
    std::uint32_t downwindCellIndex = 0U;
    double sweptAreaSquareMeters = 0.0;
    double edgeLengthMeters = 0.0;
    double rawNormalVelocityMetersPerSecond = 0.0;
    double convergenceVelocityMetersPerSecond = 0.0;
    double yieldFraction = 0.0;
    double riftRetention = 1.0;
    core::Vector3Double scaledUpwindTangent; // centerDistanceMeters * outwardTangentFromUpwind
    std::int8_t directionSign = 0;           // +1 = first->second, -1 = second->first, 0 = stationary
};

} // namespace derivean::simulation::columnTectonics
