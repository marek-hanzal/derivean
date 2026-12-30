#include "terrain-tile-manager/fn/PlanCdlodTerrainQuadtree.hpp"

#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/constant/SurfaceVoxelHeight.hpp"
#include "surface-volumetric-terrain/fn/VolumetricTerrainBrickCulling.hpp"
#include "terrain-tile-manager/constant/TerrainTileManagerConstants.hpp"
#include "terrain-tile-manager/fn/BuildShadowCasterFrustum.hpp"
#include "terrain-tile-manager/fn/InternalCdlodQuadtreeTraversal.hpp"
#include "terrain-tile-manager/fn/TerrainTileQuadtreeHelpers.hpp"
#include "three-band-terrain/fn/InternalBandBReliefAnalysis.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/vec3.hpp>
#include <glm/vec4.hpp>
#include <vector>

namespace derivean::render::terrainTileManager {
namespace {

[[nodiscard]] engine::terrainArchetypes::ArchetypeLodContext buildTileLodContext(
    std::int32_t edgeMeters, double distanceThreeDimensionalMeters) noexcept {
    const std::uint32_t lodLevel = computeCdlodLodLevelForEdgeMeters(edgeMeters);
    const double edgeDouble = static_cast<double>(edgeMeters);
    const double filterWidthMeters = edgeDouble / static_cast<double>(cdlodTileCellsPerSide);
    const double metersPerPixel = std::max(distanceThreeDimensionalMeters / 600.0, 0.005);
    return engine::terrainArchetypes::ArchetypeLodContext{
        .lodLevel = lodLevel,
        .tileEdgeMeters = edgeDouble,
        .distanceToObserverMeters = distanceThreeDimensionalMeters,
        .horizontalFilterWidthMeters = filterWidthMeters,
        .metersPerPixel = metersPerPixel,
    };
}

} // namespace

void planCdlodTerrainQuadtree(const engine::surfaceExplorer::SurfaceExplorer& explorer,
                              const engine::surfaceExplorer::SurfaceRelief& relief, double planetRadiusMeters,
                              const world::PlanetSurfaceUniforms& surfaceUniforms,
                              const TerrainTileCpuCacheMap& tileCache,
                              CdlodQuadtreeHysteresisState& hysteresisStateInOut,
                              std::vector<DesiredTerrainTile>& desiredCameraTilesOut,
                              std::vector<DesiredTerrainTile>& desiredShadowOnlyTilesOut) {
    desiredCameraTilesOut.clear();
    desiredShadowOnlyTilesOut.clear();

    const glm::dvec2 observerChart = explorer.chartMeters;
    const double observerAltitude = detail::sanitizeObserverAltitudeMeters(explorer.altitudeMeters);
    const std::int32_t snappedCenterEast =
        detail::snapCoordinateDown(static_cast<std::int32_t>(std::lround(observerChart.x)), cdlodMaximumTileEdgeMeters);
    const std::int32_t snappedCenterSouth =
        detail::snapCoordinateDown(static_cast<std::int32_t>(std::lround(observerChart.y)), cdlodMaximumTileEdgeMeters);

    if (hysteresisStateInOut.initialized) {
        const double deltaEast = observerChart.x - hysteresisStateInOut.lastObserverChartMeters.x;
        const double deltaSouth = observerChart.y - hysteresisStateInOut.lastObserverChartMeters.y;
        const bool rootShifted = snappedCenterEast != hysteresisStateInOut.rootOriginEastMeters ||
                                 snappedCenterSouth != hysteresisStateInOut.rootOriginSouthMeters;
        if (rootShifted || deltaEast * deltaEast + deltaSouth * deltaSouth >
                               cdlodQuadtreeTeleportResetMeters * cdlodQuadtreeTeleportResetMeters) {
            hysteresisStateInOut.sortedPreviousSplitKeys.clear();
        }
    }

    const std::int32_t rootMinimumEast = snappedCenterEast - cdlodRootHalfExtentMeters;
    const std::int32_t rootMaximumEast = snappedCenterEast + cdlodRootHalfExtentMeters;
    const std::int32_t rootMinimumSouth = snappedCenterSouth - cdlodRootHalfExtentMeters;
    const std::int32_t rootMaximumSouth = snappedCenterSouth + cdlodRootHalfExtentMeters;

    detail::SplitNodeSet& activeSplits = hysteresisStateInOut.activeSplitsScratch;
    activeSplits.clear();
    if (activeSplits.bucket_count() < 1024U) {
        activeSplits.reserve(std::max<std::size_t>(hysteresisStateInOut.sortedPreviousSplitKeys.size() + 64U, 1024U));
    }
    for (std::int32_t north = rootMinimumSouth; north < rootMaximumSouth; north += cdlodRootHalfExtentMeters) {
        for (std::int32_t west = rootMinimumEast; west < rootMaximumEast; west += cdlodRootHalfExtentMeters) {
            detail::collectSplitNodes(activeSplits, observerChart, observerAltitude, west, north,
                                      cdlodRootHalfExtentMeters, hysteresisStateInOut.sortedPreviousSplitKeys);
        }
    }
    detail::enforceTwoToOneQuadtreeBalance(activeSplits, rootMinimumEast, rootMaximumEast, rootMinimumSouth,
                                           rootMaximumSouth, hysteresisStateInOut.balanceQueueScratch);

    hysteresisStateInOut.sortedPreviousSplitKeys.assign(activeSplits.begin(), activeSplits.end());
    std::ranges::sort(hysteresisStateInOut.sortedPreviousSplitKeys);
    hysteresisStateInOut.lastObserverChartMeters = observerChart;
    hysteresisStateInOut.lastObserverAltitudeMeters = observerAltitude;
    hysteresisStateInOut.rootOriginEastMeters = snappedCenterEast;
    hysteresisStateInOut.rootOriginSouthMeters = snappedCenterSouth;
    hysteresisStateInOut.initialized = true;

    std::vector<TerrainTileBoundsKey>& allLeaves = hysteresisStateInOut.allLeavesScratch;
    allLeaves.clear();
    allLeaves.reserve(activeSplits.size() * 3U + 16U);
    for (std::int32_t north = rootMinimumSouth; north < rootMaximumSouth; north += cdlodRootHalfExtentMeters) {
        for (std::int32_t west = rootMinimumEast; west < rootMaximumEast; west += cdlodRootHalfExtentMeters) {
            detail::emitQuadtreeLeaves(activeSplits, west, north, cdlodRootHalfExtentMeters, allLeaves);
        }
    }

    std::array<glm::vec4, 6U> cameraPlanes{};
    const std::size_t cameraPlaneCount =
        world::extractVolumetricClipFrustumPlanes(surfaceUniforms.viewProjection, true, cameraPlanes);
    const detail::DirectionalShadowCasterFrustum outerShadowFrustum =
        detail::buildOuterShadowCasterFrustum(explorer, surfaceUniforms);
    const glm::vec3 eyeMeters(surfaceUniforms.eyeMetersAndRadius);
    const double yawRadians = engine::surfaceExplorer::surfaceChartYawRadians(explorer);
    const glm::dvec2 forwardChartDirection{std::sin(yawRadians), -std::cos(yawRadians)};

    const double planetaryMinimumElevation = relief.planetaryCells
                                                 ? (static_cast<double>(relief.planetaryCells->minimumTopLayer) *
                                                        engine::surfaceExplorer::surfaceVoxelHeightMeters -
                                                    700.0)
                                                 : -4'000.0;
    const double planetaryMaximumElevation = relief.planetaryCells
                                                 ? (static_cast<double>(relief.planetaryCells->maximumTopLayer) *
                                                        engine::surfaceExplorer::surfaceVoxelHeightMeters +
                                                    1'800.0)
                                                 : 8'000.0;
    const double eyeHeightAboveMinimumMeters =
        std::max(static_cast<double>(eyeMeters.y) - planetaryMinimumElevation, 50.0);
    const double reliefSpanMeters = std::max(planetaryMaximumElevation - planetaryMinimumElevation, 1'000.0);
    const double geometricHorizonCutoffMeters =
        std::sqrt(2.0 * planetRadiusMeters * (eyeHeightAboveMinimumMeters + reliefSpanMeters)) +
        std::sqrt(2.0 * planetRadiusMeters * reliefSpanMeters) + 65'536.0;

    desiredCameraTilesOut.reserve(allLeaves.size() / 3U + 32U);
    desiredShadowOnlyTilesOut.reserve(128U);
    for (const TerrainTileBoundsKey& boundsKey : allLeaves) {
        const double minimumEast = static_cast<double>(boundsKey.westMeters);
        const double minimumSouth = static_cast<double>(boundsKey.northMeters);
        const double edgeDouble = static_cast<double>(boundsKey.edgeMeters);
        const double horizontalDistance = detail::computeHorizontalTileDistanceMeters(
            observerChart, minimumEast, minimumEast + edgeDouble, minimumSouth, minimumSouth + edgeDouble);
        if (horizontalDistance > geometricHorizonCutoffMeters + edgeDouble) {
            continue;
        }
        glm::vec3 minimumCurved{0.0f};
        glm::vec3 maximumCurved{0.0f};
        if (const auto cacheIterator = tileCache.find(boundsKey); cacheIterator != tileCache.end() &&
                                                                  cacheIterator->second.tile &&
                                                                  cacheIterator->second.tile->hasCurvedBounds) {
            minimumCurved = cacheIterator->second.tile->minimumCurvedMeters;
            maximumCurved = cacheIterator->second.tile->maximumCurvedMeters;
        } else {
            world::detail::expandBandBTileCurvedBounds(
                minimumEast, minimumEast + edgeDouble, minimumSouth, minimumSouth + edgeDouble,
                planetaryMinimumElevation, planetaryMaximumElevation, planetRadiusMeters, minimumCurved, maximumCurved);
        }
        const bool isCameraVisible = world::isVolumetricCurvedBoxVisibleInFrustum(
            minimumCurved, maximumCurved, eyeMeters, cameraPlanes, cameraPlaneCount);
        const double distanceThreeDimensional = std::hypot(horizontalDistance, observerAltitude);
        if (isCameraVisible) {
            desiredCameraTilesOut.push_back(DesiredTerrainTile{
                .boundsKey = boundsKey,
                .lodContext = buildTileLodContext(boundsKey.edgeMeters, distanceThreeDimensional),
                .horizontalDistanceMeters = horizontalDistance,
                .streamPriorityDistanceMeters = detail::computeStreamPriorityDistanceMeters(
                    boundsKey, horizontalDistance, observerChart, forwardChartDirection, true),
                .isCameraVisible = true,
            });
        } else if (outerShadowFrustum.active && boundsKey.edgeMeters <= cdlodShadowCasterMaximumEdgeMeters &&
                   (horizontalDistance < cdlodShadowCasterCutoffRadiusMeters ||
                    (horizontalDistance < cdlodFarShadowCasterCutoffRadiusMeters &&
                     world::isVolumetricCurvedBoxVisibleInFrustum(minimumCurved, maximumCurved, eyeMeters,
                                                                  outerShadowFrustum.planes,
                                                                  outerShadowFrustum.planeCount)))) {
            desiredShadowOnlyTilesOut.push_back(DesiredTerrainTile{
                .boundsKey = boundsKey,
                .lodContext = buildTileLodContext(boundsKey.edgeMeters, distanceThreeDimensional),
                .horizontalDistanceMeters = horizontalDistance,
                .streamPriorityDistanceMeters = detail::computeStreamPriorityDistanceMeters(
                    boundsKey, horizontalDistance, observerChart, forwardChartDirection, false),
                .isCameraVisible = false,
            });
        }
    }
}

} // namespace derivean::render::terrainTileManager
