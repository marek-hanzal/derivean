#pragma once

#include "planet-columns/schema/PlanetColumns.hpp"
#include "regional-landscape/schema/MesoscaleStratifiedTileData.hpp"
#include "regional-landscape/schema/RegionalLandscapeQueryContext.hpp"
#include "regional-landscape/schema/RegionalLandscapeTileKey.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <cstdint>

namespace derivean::engine::regionalLandscape {

class RegionalLandscapeCache;

struct MesoscaleTileSolveInputs {
    const world::voronoiSphere::VoronoiSphereGrid* grid = nullptr;
    const simulation::planetColumns::PlanetColumns* sourceColumns = nullptr;
    const RegionalLandscapeCache* regionalCache = nullptr;
    const RegionalLandscapeQueryContext* queryContext = nullptr;
    double planetRadiusMeters = 6'371'000.0;
    std::uint64_t planetSeed = 0U;
    std::uint32_t mesoscaleTilesPerCubeFace = 5'120U;
};

// Solves a single ~16 m cubed-sphere stratified mesoscale tile coupled to the ~500 m regional drainage & relief
// baseline, the conservative ~2 km StratigraphicInventorySubgrid, and planet-anchored 3D brittle discontinuities.
[[nodiscard]] MesoscaleStratifiedTileData solveMesoscaleStratifiedTile(const RegionalLandscapeTileKey& tileKey,
                                                                       const MesoscaleTileSolveInputs& solveInputs);

} // namespace derivean::engine::regionalLandscape
