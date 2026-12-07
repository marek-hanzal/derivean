#pragma once

#include <cstdint>

namespace derivean::engine::gpu {

// Compact 24-byte planetary vertex snapshot keyed by (planetSnapshotEpoch, cellIndex) so long-distance
// surface travel journals reconstruct bit-identical 48-triangle Delaunay patches without duplicating
// 6 KB patches per shift (#107).
struct CompactPlanetCellSnapshot {
    float bedrockElevationMeters = 0.0f;
    float fluidDepthMeters = 2000.0f;
    float depthEnthalpyHigh = 0.0f;
    float depthEnthalpyLow = 0.0f;
    float chemicalCrustThicknessMeters = 0.0f;
    float crustFelsicFraction = 0.0f;
};

constexpr std::uint64_t makePlanetCellSnapshotKey(
    std::uint64_t planetSnapshotEpoch,
    std::uint32_t cellIndex
) noexcept {
    return (planetSnapshotEpoch << 20U) | (static_cast<std::uint64_t>(cellIndex) & 0xFFFFFULL);
}

} // namespace derivean::engine::gpu
