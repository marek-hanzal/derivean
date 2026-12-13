#pragma once

#include "planet-probe/fn/DescribeMaterial.hpp"
#include "world-terrain/fn/TerrainColumn.hpp"

#include <nlohmann/json.hpp>

namespace derivean::simulation::planet {

[[nodiscard]] inline nlohmann::json describeTerrain(const world::TerrainColumn& column, double heightMeters,
                                                    const world::VolumeAddress& owner, world::MaterialState state) {
    const bool gap = world::hasTerrainGap(column);
    const bool contains = world::terrainContains(column, heightMeters);
    return {{"surfaceHeightMeters", column.surfaceHeightMeters},
            {"depthBelowSurfaceMeters", column.surfaceHeightMeters - heightMeters},
            {"floorHeightMeters", gap ? nlohmann::json(column.floorHeightMeters) : nullptr},
            {"ceilingHeightMeters", gap ? nlohmann::json(column.ceilingHeightMeters) : nullptr},
            {"faultMarkerIndex", column.faultMarkerIndex ? nlohmann::json(*column.faultMarkerIndex) : nullptr},
            {"containsPoint", contains},
            {"insideGap", gap && heightMeters <= column.surfaceHeightMeters && !contains},
            {"ownerAddress", describeAddress(owner)},
            {"materialState", materialStateName(state)}};
}

} // namespace derivean::simulation::planet
