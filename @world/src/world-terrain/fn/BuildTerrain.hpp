#pragma once

#include "world-grid/schema/WorldGrid.hpp"
#include "world-terrain/schema/Terrain.hpp"

#include <memory>
#include <span>

namespace derivean::world {

[[nodiscard]] std::shared_ptr<const Terrain> buildTerrain(const WorldGrid& grid,
                                                          std::span<const double> surfaceDisplacementsMeters,
                                                          std::vector<TerrainRift> rifts);

[[nodiscard]] inline std::span<const std::uint32_t> terrainRiftIndices(const Terrain& terrain,
                                                                       std::uint32_t cell) noexcept {
    const auto offset = terrain.offsets[cell];
    return std::span{terrain.indices}.subspan(offset, terrain.offsets[cell + 1] - offset);
}

} // namespace derivean::world
