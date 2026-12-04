#pragma once

#include "terrain/fn/Terrain.hpp"

namespace derivean::terrain {

material::Material rockAtDepth(const TerrainColumn& column, double depth);

void applyVolcanicDeposit(TerrainColumn& column, const volcanism::VolcanicDepositSnapshot* deposits,
                          geometry::Vec3 u, double filterMeters, geometry::Vec3& gradient);

} // namespace derivean::terrain
