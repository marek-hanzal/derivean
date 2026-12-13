#pragma once

#include "world-terrain/fn/EquivalentHeight.hpp"
#include "world-terrain/schema/TerrainColumn.hpp"

namespace derivean::world {

// In equivalent metres the old floor stays below the fill even when
// the last free interval has closed against the underside of the lip.
[[nodiscard]] inline double underthrustFloorMeters(const TerrainColumn& terrain,
                                                   double referenceRadiusMeters) noexcept {
    return equivalentHeightMeters(referenceRadiusMeters, terrain.floorHeightMeters) -
           terrain.undercutLavaThicknessMeters;
}

// Test solid infill before resolving ties at the body's caps. Even a
// mark ending exactly at the lip must stop there.
[[nodiscard]] inline bool insideUndercutLava(const TerrainColumn& terrain, double referenceRadiusMeters,
                                             double heightMeters) noexcept {
    return terrain.undercutLavaThicknessMeters > 0. && heightMeters < terrain.floorHeightMeters &&
           equivalentHeightMeters(referenceRadiusMeters, heightMeters) >=
               underthrustFloorMeters(terrain, referenceRadiusMeters);
}

} // namespace derivean::world
