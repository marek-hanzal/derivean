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
    // Lobes can overlap each other and a rift. Their summed thickness
    // raises the bed, whereas a channel fill stays inside its rift limits.
    const double lava = terrain.lava.maximumThicknessMeters.empty() ? 0. : terrain.lava.maximumThicknessMeters[cell];
    if (terrain.base.patches.empty()) {
        return {lower, lava + upper};
    }
    const auto bed = terrainPatchLimits(terrain.base.patches[cell]);
    return {bed.min + lower, bed.max + lava + upper};
}

} // namespace derivean::world
