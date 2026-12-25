#pragma once

#include "surface-chunk-cache/fn/HashSurfaceChunkKeys.hpp"
#include "surface-explorer/fn/ProjectSurfaceChart.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-explorer/schema/SurfaceExplorerView.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/LocateSurfaceReliefTriangle.hpp"
#include "surface-relief/fn/PrepareChartRegionImpactCraters.hpp"
#include "surface-relief/schema/PlanetarySurfaceRelief.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "surface-rock-formations/constant/RockFormationConstants.hpp"
#include "surface-rock-formations/fn/EvaluateRockFormationPotential.hpp"
#include "surface-rock-formations/schema/RockFormationTileKey.hpp"
#include "surface-rock-formations/service/RockFormationMeshCache.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <vector>

namespace derivean::render::world {

using RockFormationFrustumPlanes = std::array<glm::dvec3, 5U>;

[[nodiscard]] inline std::uint64_t computeRockFormationPlanetRevision(
    const engine::surfaceExplorer::SurfaceRelief& relief,
    const engine::surfaceExplorer::PlanetarySurfaceRelief& planetary) noexcept {
    std::uint64_t combined = mixSurfaceChunkHash(relief.baseRevision);
    combined ^= mixSurfaceChunkHash(planetary.planetSeed + combined);
    combined ^= mixSurfaceChunkHash(
        (planetary.sourceRunIdentity != 0U ? planetary.sourceRunIdentity : relief.sourceRunIdentity) + combined);
    combined ^= mixSurfaceChunkHash(
        (planetary.sourceMatterRevision != 0U ? planetary.sourceMatterRevision : relief.sourceMatterRevision) +
        combined);
    combined ^= mixSurfaceChunkHash(planetary.sourceCrustalSurfaceRevision + combined);
    return combined == 0U ? 1U : combined;
}

[[nodiscard]] inline RockFormationFrustumPlanes buildRockFormationFrustumPlanes(
    const engine::surfaceExplorer::SurfaceExplorerView& view, double tangentHalfVerticalFieldOfView,
    double aspectRatio) noexcept {
    const double safeAspectRatio = (std::isfinite(aspectRatio) && aspectRatio > 0.1) ? aspectRatio : 1.6;
    const double tangentHorizontal = tangentHalfVerticalFieldOfView * safeAspectRatio;
    const glm::dvec3 viewUp = glm::cross(view.right, view.look);
    return RockFormationFrustumPlanes{
        view.look,
        view.look * tangentHorizontal + view.right,
        view.look * tangentHorizontal - view.right,
        view.look * tangentHalfVerticalFieldOfView + viewUp,
        view.look * tangentHalfVerticalFieldOfView - viewUp,
    };
}

[[nodiscard]] inline bool isRockFormationBoxInFrustum(const RockFormationFrustumPlanes& frustum,
                                                      const glm::dvec3& eyeMeters, const glm::dvec3& boxCenterMeters,
                                                      const glm::dvec3& boxHalfExtentsMeters) noexcept {
    const glm::dvec3 relative = boxCenterMeters - eyeMeters;
    for (const glm::dvec3& normal : frustum) {
        const double supportRadius = std::abs(normal.x) * boxHalfExtentsMeters.x +
                                     std::abs(normal.y) * boxHalfExtentsMeters.y +
                                     std::abs(normal.z) * boxHalfExtentsMeters.z;
        if (glm::dot(normal, relative) + supportRadius < 0.0) {
            return false;
        }
    }
    return true;
}

// Selects visible active 16 m rock-formation tile keys sorted nearest-first within 256 m (LOD0 <= 96 m, LOD1 <= 256 m).
// Rejects inactive provinces across the full 512 m window in O(1) (~50 ns) via geodesic Delaunay triangle convexity.
inline void selectVisibleRockFormationTileKeys(
    const engine::surfaceExplorer::SurfaceExplorer& explorer, const engine::surfaceExplorer::SurfaceExplorerView& view,
    double radiusMeters, double aspectRatio, double tangentHalfVerticalFieldOfView,
    const engine::surfaceExplorer::PlanetarySurfaceRelief& planetary, std::uint64_t planetRevision,
    const engine::surfaceRockFormations::RockFormationMeshCache& meshCache, std::size_t maximumTileCount,
    std::vector<engine::surfaceRockFormations::RockFormationTileKey>& selectedKeysOut) {
    using namespace engine::surfaceExplorer;
    using namespace engine::surfaceRockFormations;
    selectedKeysOut.clear();

    if (!hasValidPlanetarySurfaceRelief(planetary) || !planetary.grid || !planetary.processFields.valid ||
        !planetary.processFields.hasActiveMultiscaleLandforms || !(radiusMeters > 0.0) || maximumTileCount == 0U) {
        return;
    }

    const double altitudeAboveGroundMeters =
        (explorer.flying && std::isfinite(explorer.altitudeMeters) && explorer.altitudeMeters > 0.0)
            ? explorer.altitudeMeters
            : 0.0;
    const double maximumDistanceMeters = rockFormationLodOneMaximumDistanceMeters;
    if (altitudeAboveGroundMeters > maximumDistanceMeters + rockFormationMaximumHeightMeters + 16.0) {
        return;
    }

    const double searchExtentMeters = rockFormationLodOneMaximumDistanceMeters + rockFormationTileSizeMeters;
    const glm::dvec2 regionMinimumMeters = explorer.chartMeters - glm::dvec2{searchExtentMeters};
    const glm::dvec2 regionMaximumMeters = explorer.chartMeters + glm::dvec2{searchExtentMeters};

    // Fast O(1) 5-point geodesic convexity early-out rejecting >90% of the planetary surface before any tile loop.
    const auto chartToWorldDirection = [&](glm::dvec2 chartMeters) noexcept -> core::Vector3Double {
        const glm::dvec2 slope = chartMeters / radiusMeters;
        const glm::dvec3 unit = glm::normalize(surfaceDirectionToWorld(explorer, {slope.x, 1.0, slope.y}));
        return {unit.x, unit.y, unit.z};
    };
    const auto& grid = *planetary.grid;
    std::uint32_t hintTriangleIndex = invalidDelaunayTriangleHint;
    const auto centerLocation = derivean::world::voronoiSphere::locateDelaunayBarycentricWithHint(
        grid, chartToWorldDirection(explorer.chartMeters), hintTriangleIndex);
    hintTriangleIndex = centerLocation.triangleIndex;
    bool allFivePointsShareTriangle = centerLocation.triangleIndex < grid.triangles.size();
    if (allFivePointsShareTriangle) {
        const std::array<glm::dvec2, 4U> regionCorners{{
            {regionMinimumMeters.x, regionMinimumMeters.y},
            {regionMaximumMeters.x, regionMinimumMeters.y},
            {regionMinimumMeters.x, regionMaximumMeters.y},
            {regionMaximumMeters.x, regionMaximumMeters.y},
        }};
        std::uint32_t cornerHint = centerLocation.triangleIndex;
        for (const glm::dvec2& corner : regionCorners) {
            const auto cornerLocation = derivean::world::voronoiSphere::locateDelaunayBarycentricWithHint(
                grid, chartToWorldDirection(corner), cornerHint);
            if (cornerLocation.triangleIndex != centerLocation.triangleIndex) {
                allFivePointsShareTriangle = false;
                break;
            }
        }
        if (allFivePointsShareTriangle &&
            !triangleMayActivateRockFormations(planetary, grid.triangles[centerLocation.triangleIndex].vertexIndices)) {
            return;
        }
    }

    SingleDelaunayTriangleRegion sharedSingleTriangle{};
    if (allFivePointsShareTriangle) {
        simulation::crustalImpacts::RegionalImpactCraterSet unusedCraters{};
        prepareChartRegionImpactCraters(planetary, explorer, radiusMeters, regionMinimumMeters, regionMaximumMeters,
                                        unusedCraters, &hintTriangleIndex, &sharedSingleTriangle, 0U);
    }
    const SingleDelaunayTriangleRegion* activeSingleTriangle =
        sharedSingleTriangle.valid ? &sharedSingleTriangle : nullptr;

    const RockFormationFrustumPlanes frustum =
        buildRockFormationFrustumPlanes(view, tangentHalfVerticalFieldOfView, aspectRatio);
    const glm::dvec3 observerChartSurfacePoint = projectSurfaceChart(explorer.chartMeters, radiusMeters);
    const glm::dvec3 observerChartUp = surfaceChartUp(explorer.chartMeters, radiusMeters);
    const double observerEyeElevationMeters = glm::dot(view.eyeMeters - observerChartSurfacePoint, observerChartUp);
    const double estimatedGroundElevationMeters = observerEyeElevationMeters - altitudeAboveGroundMeters;
    const auto sampleSingleTriangleMacroElevation = [&](glm::dvec2 chartMeters) noexcept {
        const glm::dvec2 slope = chartMeters / radiusMeters;
        const glm::dvec3 direction = glm::normalize(surfaceDirectionToWorld(explorer, {slope.x, 1.0, slope.y}));
        const auto located = locatePlanetaryDelaunayTriangleWithHint(planetary, direction, hintTriangleIndex, true,
                                                                     activeSingleTriangle);
        return located.barycentricWeights[0U] * located.vertexElevations[0U] +
               located.barycentricWeights[1U] * located.vertexElevations[1U] +
               located.barycentricWeights[2U] * located.vertexElevations[2U];
    };
    const double observerMacroElevationMeters = activeSingleTriangle != nullptr
                                                    ? sampleSingleTriangleMacroElevation(explorer.chartMeters)
                                                    : estimatedGroundElevationMeters;

    const int centerTileIndexX = static_cast<int>(std::floor(explorer.chartMeters.x / rockFormationTileSizeMeters));
    const int centerTileIndexZ = static_cast<int>(std::floor(explorer.chartMeters.y / rockFormationTileSizeMeters));
    const int searchRadiusTiles = static_cast<int>(std::ceil(maximumDistanceMeters / rockFormationTileSizeMeters));

    struct CandidateTile {
        RockFormationTileKey key{};
        double distanceSquaredMeters = 0.0;
    };

    std::vector<CandidateTile> candidates;
    candidates.reserve(256U);

    for (int offsetZ = -searchRadiusTiles; offsetZ <= searchRadiusTiles; ++offsetZ) {
        const int tileIndexZ = centerTileIndexZ + offsetZ;
        const double originZ = static_cast<double>(tileIndexZ) * rockFormationTileSizeMeters;
        const double centerZ = originZ + 0.5 * rockFormationTileSizeMeters;
        for (int offsetX = -searchRadiusTiles; offsetX <= searchRadiusTiles; ++offsetX) {
            const int tileIndexX = centerTileIndexX + offsetX;
            const double originX = static_cast<double>(tileIndexX) * rockFormationTileSizeMeters;
            const double centerX = originX + 0.5 * rockFormationTileSizeMeters;
            const glm::dvec2 deltaHorizontal = glm::dvec2{centerX, centerZ} - explorer.chartMeters;
            const double distanceThreeDimensionalSquared =
                glm::dot(deltaHorizontal, deltaHorizontal) + altitudeAboveGroundMeters * altitudeAboveGroundMeters;
            if (distanceThreeDimensionalSquared > maximumDistanceMeters * maximumDistanceMeters) {
                continue;
            }
            const std::uint32_t levelOfDetail =
                distanceThreeDimensionalSquared <=
                        rockFormationLodZeroMaximumDistanceMeters * rockFormationLodZeroMaximumDistanceMeters
                    ? 0U
                    : 1U;
            const RockFormationTileKey tileKey{tileIndexX, tileIndexZ, levelOfDetail, planetRevision};
            const auto residentTile = meshCache.findResidentTile(tileKey);
            if (residentTile && !residentTile->hasGeometry()) {
                continue;
            }
            const glm::dvec2 tileCenterChart{centerX, centerZ};
            const double baseFloorElevationMeters =
                activeSingleTriangle != nullptr
                    ? (estimatedGroundElevationMeters +
                       (sampleSingleTriangleMacroElevation(tileCenterChart) - observerMacroElevationMeters))
                    : estimatedGroundElevationMeters;
            const double boxVerticalHalfExtentMeters = activeSingleTriangle != nullptr ? 36.0 : 48.0;
            const double boxCenterElevationMeters = baseFloorElevationMeters + 0.5 * rockFormationMaximumHeightMeters;
            const glm::dvec3 boxCenterMeters = projectSurfaceChart(tileCenterChart, radiusMeters) +
                                               surfaceChartUp(tileCenterChart, radiusMeters) * boxCenterElevationMeters;
            const glm::dvec3 boxHalfExtentsMeters{0.5 * rockFormationTileSizeMeters + 1.0, boxVerticalHalfExtentMeters,
                                                  0.5 * rockFormationTileSizeMeters + 1.0};
            if (!isRockFormationBoxInFrustum(frustum, view.eyeMeters, boxCenterMeters, boxHalfExtentsMeters)) {
                continue;
            }
            if (!residentTile && !doesRockFormationTileActivate(explorer, planetary, radiusMeters, {originX, originZ},
                                                                &hintTriangleIndex, activeSingleTriangle)) {
                continue;
            }
            candidates.push_back(CandidateTile{tileKey, distanceThreeDimensionalSquared});
        }
    }

    std::ranges::sort(candidates, [](const CandidateTile& first, const CandidateTile& second) noexcept {
        if (first.distanceSquaredMeters != second.distanceSquaredMeters) {
            return first.distanceSquaredMeters < second.distanceSquaredMeters;
        }
        if (first.key.tileIndexZ != second.key.tileIndexZ) {
            return first.key.tileIndexZ < second.key.tileIndexZ;
        }
        return first.key.tileIndexX < second.key.tileIndexX;
    });

    const std::size_t emittedCount = std::min(candidates.size(), maximumTileCount);
    selectedKeysOut.reserve(emittedCount);
    for (std::size_t index = 0U; index < emittedCount; ++index) {
        selectedKeysOut.push_back(candidates[index].key);
    }
}

} // namespace derivean::render::world
