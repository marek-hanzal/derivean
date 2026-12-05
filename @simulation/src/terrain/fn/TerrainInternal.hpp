#pragma once

#include "terrain/fn/Terrain.hpp"

namespace derivean::terrain {

material::Material rockAtDepth(const TerrainColumn& column, double depth);

void applyVolcanicDeposit(TerrainColumn& column, const volcanism::VolcanicDepositSnapshot* deposits,
                          geometry::Vec3 u, double filterMeters, geometry::Vec3& gradient);

void applyFloatingSeaIce(TerrainColumn& column, const TerrainContext& ctx,
                         const grid::TriangleSample& tri, bool primordial);

void applyCascadeSample(TerrainColumn& column, const TerrainContext& ctx,
                        geometry::Vec3 u, double filterMeters, bool primordial,
                        TerrainBreakdown* breakdown);

void applyImpactRelief(const TerrainContext& ctx, geometry::Vec3 u, int32_t cellHint,
                       double filterMeters, TerrainColumn& column, geometry::Vec3& gradient,
                       TerrainBreakdown* breakdown);

} // namespace derivean::terrain
