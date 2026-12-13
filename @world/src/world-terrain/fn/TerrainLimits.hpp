#pragma once

#include "world-terrain-base/fn/TerrainPatchLimits.hpp"
#include "world-terrain/fn/BuildTerrain.hpp"
#include "world-terrain/fn/RiftSection.hpp"

namespace derivean::world {

// In equivalent metres the floor on the lower side and the raised lip
// on the higher side bound every part of this disjoint contact.
[[nodiscard]] inline std::ranges::minmax_result<double> terrainRiftLimits(const TerrainRift& rift) noexcept {
    const double step = std::abs(rift.halfStepMeters);
    return {-step - rift.overlapMeters, step + riftOpeningSquareMeters(rift) / rift.flankWidthMeters};
}

[[nodiscard]] inline std::ranges::minmax_result<double> terrainColumnLimits(const Terrain& terrain,
                                                                            std::uint32_t cell) noexcept {
    double lower = 0., upper = 0.;
    for (const auto index : terrainRiftIndices(terrain, cell)) {
        const auto bounds = terrainRiftLimits(terrain.rifts[index]);
        lower = std::min(lower, bounds.min);
        upper = std::max(upper, bounds.max);
    }
    if (!terrain.base.patches.empty()) {
        const auto bounds = terrainPatchLimits(terrain.base.patches[cell]);
        lower += bounds.min;
        upper += bounds.max;
    }
    return {lower, upper};
}

} // namespace derivean::world
