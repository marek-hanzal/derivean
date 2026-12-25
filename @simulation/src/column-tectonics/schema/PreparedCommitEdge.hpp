#pragma once

#include <cstdint>

namespace derivean::simulation::columnTectonics {

// Compact per-edge commit descriptors consumed by Fused Cell Pass 4 (avoids cross-touching PreparedAdvectionEdge and
// edgeRiftOpeningFactor on every incident edge lookup).
struct PreparedCommitEdge {
    std::uint32_t firstCellIndex = 0U;
    std::uint32_t secondCellIndex = 0U;
    double directionSign = 0.0; // +1 = first->second, -1 = second->first, 0 = stationary
    double sweptAreaSquareMeters = 0.0;
    double downwindLithosphereAreaFactor = 0.0; // min(0.45, sweptArea / upwindArea) * upwindArea
    double riftRetention = 1.0;                 // clamp(1 - edgeRiftOpeningFactor, 0, 1)
};

} // namespace derivean::simulation::columnTectonics
