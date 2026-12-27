#pragma once

#include "planet-columns/schema/PlanetColumns.hpp"
#include "regional-landscape/constant/RegionalLandscapeConstants.hpp"
#include "regional-landscape/schema/RegionalLandscapeQueryContext.hpp"
#include "regional-landscape/schema/RegionalLandscapeTileData.hpp"
#include "regional-landscape/schema/RegionalLandscapeTileKey.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <cstdint>

namespace derivean::engine::regionalLandscape {

struct RegionalTileSolveInputs {
    const world::voronoiSphere::VoronoiSphereGrid* grid = nullptr;
    const simulation::planetColumns::PlanetColumns* sourceColumns = nullptr;
    const RegionalLandscapeQueryContext* queryContext = nullptr;
    double planetRadiusMeters = referenceEarthRadiusMeters;
    std::uint64_t planetSeed = 0U;
    std::uint32_t tilesPerCubeFace = referenceEarthTilesPerCubeFace;
};

// Deterministically solves a 224x224 regional physical landscape tile (160x160 core + 32-cell apron) using
// Priority-Flood + lagged-receiver point-implicit O(N) FastScape stream-power + alluvial deposition + glacial U-trough
// abrasion + Roering nonlinear hillslope diffusion + 3D differential lithology + causal local mass conservation.
[[nodiscard]] RegionalLandscapeTileData solveRegionalLandscapeTile(const RegionalLandscapeTileKey& tileKey,
                                                                   const RegionalTileSolveInputs& solveInputs);

} // namespace derivean::engine::regionalLandscape
