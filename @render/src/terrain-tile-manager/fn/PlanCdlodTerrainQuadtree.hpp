#pragma once

#include "planet-surface/schema/PlanetSurfaceUniforms.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "terrain-archetypes/schema/ArchetypeLodContext.hpp"
#include "terrain-tile-manager/schema/CachedTerrainTileEntry.hpp"
#include "terrain-tile-manager/schema/TerrainTileBoundsKey.hpp"

#include <cstdint>
#include <glm/vec2.hpp>
#include <vector>

namespace derivean::render::terrainTileManager {

struct DesiredTerrainTile {
    TerrainTileBoundsKey boundsKey{};
    engine::terrainArchetypes::ArchetypeLodContext lodContext{};
    double horizontalDistanceMeters = 0.0;
    double streamPriorityDistanceMeters = 0.0;
    bool isCameraVisible = true;
};

struct CdlodQuadtreeHysteresisState {
    std::vector<TerrainTileBoundsKey> sortedPreviousSplitKeys;
    TerrainTileBoundsSet activeSplitsScratch;
    std::vector<TerrainTileBoundsKey> balanceQueueScratch;
    std::vector<TerrainTileBoundsKey> allLeavesScratch;
    std::vector<DesiredTerrainTile> prioritizedDesiredScratch;
    std::vector<DesiredTerrainTile> missingOrStaleDesiredScratch;
    glm::dvec2 lastObserverChartMeters{0.0, 0.0};
    double lastObserverAltitudeMeters = 0.0;
    std::int32_t rootOriginEastMeters = 0;
    std::int32_t rootOriginSouthMeters = 0;
    bool initialized = false;

    void clear() noexcept {
        sortedPreviousSplitKeys.clear();
        activeSplitsScratch.clear();
        balanceQueueScratch.clear();
        allLeavesScratch.clear();
        prioritizedDesiredScratch.clear();
        missingOrStaleDesiredScratch.clear();
        lastObserverChartMeters = {0.0, 0.0};
        lastObserverAltitudeMeters = 0.0;
        rootOriginEastMeters = 0;
        rootOriginSouthMeters = 0;
        initialized = false;
    }
};

// Builds a balanced 2:1 64x64 CDLOD quadtree from 16 m (LOD 0) out to 262,144 m (LOD 14, 524+ km horizon) with 25%
// split/merge hysteresis, performs 6-plane 3D curved-box frustum and planetary horizon culling, collects near-field
// 360-degree shadow casters, and populates each leaf's physical ArchetypeLodContext.
void planCdlodTerrainQuadtree(const engine::surfaceExplorer::SurfaceExplorer& explorer,
                              const engine::surfaceExplorer::SurfaceRelief& relief, double planetRadiusMeters,
                              const world::PlanetSurfaceUniforms& surfaceUniforms,
                              const TerrainTileCpuCacheMap& tileCache,
                              CdlodQuadtreeHysteresisState& hysteresisStateInOut,
                              std::vector<DesiredTerrainTile>& desiredCameraTilesOut,
                              std::vector<DesiredTerrainTile>& desiredShadowOnlyTilesOut);

} // namespace derivean::render::terrainTileManager
