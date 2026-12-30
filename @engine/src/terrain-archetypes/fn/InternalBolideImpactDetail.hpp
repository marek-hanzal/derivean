#pragma once

#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <cmath>
#include <cstdint>
#include <numbers>

namespace derivean::engine::terrainArchetypes::detail {

// Evaluates shock-fractured bedrock strata & rim-scarp overhang wave along steep crater walls and central peaks.
// Bounded vertical derivative <= 0.36 for clean QEF Dual Contouring stability.
[[nodiscard]] inline double evaluateBolideImpactShockScarpWave(double heightRelativeToRimMeters,
                                                               const core::Vector3Double& queryWorldPositionMeters,
                                                               std::uint64_t planetSeed) noexcept {
    constexpr double twoPi = 2.0 * std::numbers::pi;
    const double fractureDip =
        2.2 * evaluateSmoothLatticeNoiseSigned(queryWorldPositionMeters, 64.0, planetSeed ^ 0x424F4C4431ULL);
    const double strataCoordinate = heightRelativeToRimMeters + fractureDip;
    const double primaryLedge = std::sin(twoPi * (strataCoordinate / 14.5));
    const double blockJoint = evaluateSmoothLatticeNoiseSigned(
        core::Vector3Double{queryWorldPositionMeters.coordinateX, queryWorldPositionMeters.coordinateY * 0.35,
                            queryWorldPositionMeters.coordinateZ},
        16.0, planetSeed ^ 0x424F4C4432ULL);
    const double boulderCrag =
        evaluateSmoothLatticeNoiseSigned(queryWorldPositionMeters, 6.2, planetSeed ^ 0x424F4C4433ULL);
    return (0.62 * primaryLedge + 0.34 * boulderCrag) * (0.72 + 0.28 * blockJoint);
}

} // namespace derivean::engine::terrainArchetypes::detail
