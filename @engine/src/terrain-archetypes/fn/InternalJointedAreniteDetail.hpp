#pragma once

#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <cmath>
#include <cstdint>
#include <numbers>

namespace derivean::engine::terrainArchetypes::detail {

// Shared subtle bedding-plane undulation so Band A 3D ferruginous cornices and Band A/B/C horizontal sandstone strata
// align cleanly on the exact same vertical sedimentary horizons across every pillar shaft.
[[nodiscard]] inline double evaluateJointedAreniteBeddingOffsetMeters(
    const core::Vector3Double& queryWorldPositionMeters, std::uint64_t planetSeed) noexcept {
    return 1.6 * evaluateSmoothLatticeNoiseSigned(queryWorldPositionMeters, 380.0, planetSeed ^ 0x41524542454431ULL);
}

// Evaluates uniform horizontal ferruginous ironstone cornice wave in [-0.90, +0.90] meters along vertical pillar shafts
// (analytical vertical derivative strictly bounded <= 0.40 for QEF-safe Dual Contouring).
[[nodiscard]] inline double evaluateJointedAreniteIronstoneStrataWave(
    double heightAboveChasmFloorMeters, const core::Vector3Double& queryWorldPositionMeters,
    std::uint64_t planetSeed) noexcept {
    constexpr double twoPi = 2.0 * std::numbers::pi;
    const double beddingCoordinateMeters =
        heightAboveChasmFloorMeters + evaluateJointedAreniteBeddingOffsetMeters(queryWorldPositionMeters, planetSeed);
    const double primaryIronstoneBand = std::sin(twoPi * (beddingCoordinateMeters / 11.5));
    const double majorBenchBand = std::sin(twoPi * (beddingCoordinateMeters / 23.0) + 0.85);
    return 0.58 * primaryIronstoneBand + 0.28 * majorBenchBand;
}

} // namespace derivean::engine::terrainArchetypes::detail
