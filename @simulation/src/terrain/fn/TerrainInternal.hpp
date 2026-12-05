#pragma once

#include "terrain/fn/Terrain.hpp"

namespace derivean::terrain {

material::Material rockAtDepth(const TerrainColumn& column, double depth);

void applyVolcanicDeposit(TerrainColumn& column, const volcanism::VolcanicDepositSnapshot* deposits,
                          geometry::Vec3 u, double filterMeters, geometry::Vec3& gradient);

void applyFloatingSeaIce(TerrainColumn& column, const TerrainContext& ctx,
                         const grid::TriangleSample& tri, bool primordial);

} // namespace derivean::terrain
