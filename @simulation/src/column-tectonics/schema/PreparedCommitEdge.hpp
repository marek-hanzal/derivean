#pragma once

#include <cstdint>

namespace derivean::simulation::columnTectonics {

// Compact 32-byte per-edge commit descriptor consumed exclusively by Fused Cell Pass 4 (directionSign lives in the
// 8-byte tail padding of 64-byte EdgeRawTransferPacket so Pass 3 touches one cache line per edge).
struct PreparedCommitEdge {
    std::uint32_t firstCellIndex = 0U;
    std::uint32_t secondCellIndex = 0U;
    double sweptAreaSquareMeters = 0.0;
    double downwindLithosphereAreaFactor = 0.0; // min(0.45, sweptArea / upwindArea) * upwindArea
    double riftRetention = 1.0;                 // clamp(1 - edgeRiftOpeningFactor, 0, 1)
};

} // namespace derivean::simulation::columnTectonics
