#pragma once

#include <cstdint>

namespace derivean::engine::gpu {

// Epoch-keyed planetary vertex snapshot shared by live and replayed Delaunay patches. Momentum stays in
// the planet frame so the same vertex can be projected into any landing anchor (#107, #233).
// The visible material slot is captured at that epoch for reconstruction after eviction (#235).
struct CompactPlanetCellSnapshot {
    float bedrockElevationMeters = 0.0f;
    float fluidDepthMeters = 2000.0f;
    float depthEnthalpyHigh = 0.0f;
    float depthEnthalpyLow = 0.0f;
    float chemicalCrustThicknessMeters = 0.0f;
    std::uint32_t materialIndex = 0U;
    float momentumComponentX = 0.0f;
    float momentumComponentY = 0.0f;
    float momentumComponentZ = 0.0f;
};

constexpr std::uint64_t makePlanetCellSnapshotKey(
    std::uint64_t planetSnapshotEpoch,
    std::uint32_t cellIndex
) noexcept {
    return (planetSnapshotEpoch << 20U) | (static_cast<std::uint64_t>(cellIndex) & 0xFFFFFULL);
}

} // namespace derivean::engine::gpu
