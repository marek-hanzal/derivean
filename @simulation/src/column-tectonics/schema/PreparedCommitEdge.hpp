#pragma once

#include <cstdint>

namespace derivean::simulation::columnTectonics {

// Compact 24-byte per-edge commit descriptors consumed by Fused Cell Pass 4.
struct PreparedCommitEdge {
    std::uint32_t firstCellIndex = 0U;
    std::uint32_t secondCellIndex = 0U;
    double directionSign = 0.0;                 // +1 = first->second, -1 = second->first, 0 = stationary
    double downwindLithosphereAreaFactor = 0.0; // min(0.45, sweptArea / upwindArea) * upwindArea
};

} // namespace derivean::simulation::columnTectonics
