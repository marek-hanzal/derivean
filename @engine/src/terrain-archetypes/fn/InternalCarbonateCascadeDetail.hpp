#pragma once

#include "terrain-archetypes/fn/InternalPlanetaryLandformOperators.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <cstdint>

namespace derivean::engine::terrainArchetypes::detail {

// Shared gravity-aligned vertical fluted travertine mineral-curtain rib wave in [-1, +1] projected along the local
// spherical outward unit normal so Band A 3D drapery ribs & shading are strictly vertical at any latitude.
[[nodiscard]] inline double evaluateCarbonateCascadeCurtainFluteWave(
    const core::Vector3Double& queryWorldPositionMeters, const core::Vector3Double& radialUnitDirection,
    std::uint64_t planetSeed) noexcept {
    return evaluateRadialStretchedTwoOctaveWave(queryWorldPositionMeters, radialUnitDirection, 0.16, 0.12, 11.5, 4.8,
                                                planetSeed ^ 0x464C555431ULL, planetSeed ^ 0x464C555432ULL);
}

} // namespace derivean::engine::terrainArchetypes::detail
