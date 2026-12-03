#pragma once

#include "terrain/fn/Terrain.hpp"

namespace derivean::terrain {

material::Material rockAtDepth(const TerrainColumn& column, double depth);

void applyVolcanicDeposit(TerrainColumn& column, const planet::Planet& planet, geometry::Vec3 u,
                          double filterMeters, geometry::Vec3& gradient);

} // namespace derivean::terrain
