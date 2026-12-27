#pragma once

#include "planet-columns/schema/PlanetColumns.hpp"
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
    double planetRadiusMeters = 6'371'000.0;
    std::uint64_t planetSeed = 0U;
    std::uint32_t tilesPerCubeFace = 160U;
};

// Deterministically solves a 256x256 regional physical landscape tile (192x192 core + 32-cell apron) using
// Priority-Flood + implicit O(N) FastScape stream-power + alluvial deposition + glacial U-trough abrasion +
// Roering nonlinear hillslope diffusion + 3D differential lithology.
[[nodiscard]] RegionalLandscapeTileData solveRegionalLandscapeTile(const RegionalLandscapeTileKey& tileKey,
                                                                   const RegionalTileSolveInputs& solveInputs);

} // namespace derivean::engine::regionalLandscape
