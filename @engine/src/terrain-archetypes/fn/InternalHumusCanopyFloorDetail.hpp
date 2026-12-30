#pragma once

#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalPlanetaryLandformOperators.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <cstdint>

namespace derivean::engine::terrainArchetypes::detail {

// Shared subtle organic soil-horizon undulation wave in [-0.65, +0.65] m so Band A overhanging root-bound turf lips
// and Band A/B/C stratified O -> A -> B -> C soil horizons align cleanly along every incised gully cut-bank.
[[nodiscard]] inline double evaluateHumusCanopyFloorHorizonUndulationMeters(
    const core::Vector3Double& queryWorldPositionMeters, std::uint64_t planetSeed) noexcept {
    return 0.45 * evaluateSmoothLatticeNoiseSigned(queryWorldPositionMeters, 15.0, planetSeed ^ 0x484F525A31ULL) +
           0.20 * evaluateSmoothLatticeNoiseSigned(queryWorldPositionMeters, 5.5, planetSeed ^ 0x484F525A32ULL);
}

// Gravity-aligned vertical rain-rill & root-flute wave in [-1, +1] projected along radial up for cut-bank erosion.
[[nodiscard]] inline double evaluateHumusCanopyFloorBankRillWave(const core::Vector3Double& queryWorldPositionMeters,
                                                                 const core::Vector3Double& radialUnitDirection,
                                                                 std::uint64_t planetSeed) noexcept {
    return evaluateRadialStretchedTwoOctaveWave(queryWorldPositionMeters, radialUnitDirection, 0.22, 0.16, 10.5, 4.8,
                                                planetSeed ^ 0x52494C4C31ULL, planetSeed ^ 0x52494C4C32ULL);
}

} // namespace derivean::engine::terrainArchetypes::detail
