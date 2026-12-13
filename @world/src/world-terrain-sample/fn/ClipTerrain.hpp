#pragma once

#include "world-terrain-sample/schema/TerrainPiece.hpp"
#include "world-terrain-sample/schema/TerrainTangent.hpp"
#include "world-terrain/schema/TerrainRift.hpp"
#include "world-voxel/schema/MetricCube.hpp"

#include <span>
#include <vector>

namespace derivean::world {

[[nodiscard]] bool clipTerrain(const MetricCube& cube, const TerrainTangent& tangent, VolumeAddress rock,
                               ContactWindow window, std::span<const TerrainRift> rifts,
                               std::span<const std::uint32_t> indices, std::vector<TerrainPiece>& pieces);

} // namespace derivean::world
