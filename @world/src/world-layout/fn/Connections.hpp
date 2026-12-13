#pragma once
#include "world-layout/schema/MaterialSample.hpp"
#include "world-layout/schema/SpatialPiece.hpp"
#include "world-material/schema/MaterialInventory.hpp"
#include "world-terrain-material/schema/TerrainFragment.hpp"
#include "world-voxel/schema/MetricCube.hpp"

namespace derivean::world {
bool connectPieces(MaterialSample& sample, const MaterialInventory& inventory, const MetricCube& cube,
                   const std::vector<SpatialPiece>& pieces);
bool connectTerrainPieces(MaterialSample& sample, const MetricCube& cube, const std::vector<TerrainFragment>& pieces);
} // namespace derivean::world
