#pragma once

#include "crustal-impacts/constant/ImpactScalingConstants.hpp"
#include "crustal-impacts/fn/PrepareRegionalImpactCraterSet.hpp"
#include "crustal-impacts/schema/RegionalImpactCraterSet.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/fn/PrepareChartRegionImpactCraters.hpp"
#include "surface-relief/schema/PlanetarySurfaceRelief.hpp"
#include "surface-relief/schema/SingleDelaunayTriangleRegion.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <limits>
#include <numbers>

namespace derivean::render::world {

// Selects the highest mesoscale crater band worth hoisting across a rectangular render region so sparse coarse
// heightfields, outer clipmap rings, and 5-9 point culling probes avoid synthesizing dense fine craters across
// tiles containing fewer than ~1 sample per tile. PrepareRegionalMaterialEnvelope already enforces the exact
// 36-tile hoist box cap in O(1) without synthesizing craters, while evaluateRegionalImpactCraterSetAtDirection
// evaluates [hoistedEndBandIndex, mesoscaleBandCount) per-vertex with bit-for-bit mathematical parity.
[[nodiscard]] inline std::uint32_t chooseOptimalHoistedCraterEndBand(
    const engine::surfaceExplorer::PlanetarySurfaceRelief& planetary, double /*regionRadiusMeters*/,
    double sampleSpacingMeters, std::size_t sampleCount) noexcept {
    if (!planetary.hasImpactCraters || !planetary.impactSpatialIndex ||
        !planetary.impactSpatialIndex->hasAnyActiveCraters) {
        return 0U;
    }
    if (sampleCount <= 12U) {
        return 0U;
    }
    const auto& spatialIndex = *planetary.impactSpatialIndex;
    const double faceArcLengthMeters = 0.5 * std::numbers::pi * spatialIndex.planetRadiusMeters;
    std::uint32_t optimalEndBand = 0U;
    for (std::uint32_t bandIndex = 0U; bandIndex < simulation::crustalImpacts::mesoscaleBandCount; ++bandIndex) {
        const std::uint32_t gridResolution = spatialIndex.mesoscaleBandGridResolutions[bandIndex];
        if (gridResolution == 0U) {
            optimalEndBand = bandIndex + 1U;
            continue;
        }
        const double approximateTileWidthMeters = faceArcLengthMeters / static_cast<double>(gridResolution);
        if (sampleSpacingMeters > 1.25 * approximateTileWidthMeters) {
            break;
        }
        optimalEndBand = bandIndex + 1U;
    }
    return optimalEndBand;
}

inline void populateConvexSingleTriangleFastPath(
    const engine::surfaceExplorer::PlanetarySurfaceRelief& planetary,
    const ::derivean::world::voronoiSphere::DelaunayBarycentricLocation& centerLocation,
    const std::array<core::Vector3Double, 4U>& boundaryDirections,
    engine::surfaceExplorer::SingleDelaunayTriangleRegion& singleTriangleOut) noexcept {
    singleTriangleOut.valid = false;
    if (!planetary.grid || !planetary.interpolateDelaunay || planetary.hasAuthoritativeMoltenSurface) {
        return;
    }
    const auto& grid = *planetary.grid;
    const std::size_t totalCells = grid.totalCellCount;
    if (centerLocation.triangleIndex >= grid.triangles.size() || centerLocation.nearestCellIndex >= totalCells ||
        grid.cellPolygonVertexCounts.size() != totalCells || grid.cellNeighborIndices.size() != totalCells ||
        planetary.cellElevationsMeters.size() != totalCells) {
        return;
    }
    if ((planetary.hasPlasticDamage && planetary.cellPlasticDamages.size() != totalCells) ||
        (planetary.hasStratigraphy && (planetary.cellHorizonElevationsMeters.size() != totalCells ||
                                       planetary.cellStratigraphy.size() != totalCells)) ||
        (!planetary.cellSurfaceTemperaturesKelvin.empty() &&
         planetary.cellSurfaceTemperaturesKelvin.size() != totalCells) ||
        (!planetary.cellMatteAlbedoRgb.empty() && planetary.cellMatteAlbedoRgb.size() != totalCells)) {
        return;
    }
    const auto& triangle = grid.triangles[centerLocation.triangleIndex];
    const std::uint32_t nearestCell = centerLocation.nearestCellIndex;
    const std::uint8_t neighborCount = std::min<std::uint8_t>(grid.cellPolygonVertexCounts[nearestCell], 6U);
    std::uint32_t cornerHint = centerLocation.triangleIndex;
    for (const core::Vector3Double& corner : boundaryDirections) {
        const auto cornerHit =
            ::derivean::world::voronoiSphere::locateDelaunayBarycentricWithHint(grid, corner, cornerHint);
        if (cornerHit.triangleIndex != centerLocation.triangleIndex || cornerHit.nearestCellIndex != nearestCell) {
            return;
        }
        const double nearestDot = core::computeDotProduct(corner, grid.cellDirections[nearestCell]);
        for (const std::uint32_t vertexCell : triangle.vertexIndices) {
            if (vertexCell != nearestCell && vertexCell < totalCells &&
                nearestDot - core::computeDotProduct(corner, grid.cellDirections[vertexCell]) <= 1.0e-9) {
                return;
            }
        }
        for (std::uint8_t neighborSlot = 0U; neighborSlot < neighborCount; ++neighborSlot) {
            const std::uint32_t neighborCell = grid.cellNeighborIndices[nearestCell][neighborSlot];
            if (neighborCell < totalCells &&
                nearestDot - core::computeDotProduct(corner, grid.cellDirections[neighborCell]) <= 1.0e-9) {
                return;
            }
        }
    }

    singleTriangleOut.triangleIndex = centerLocation.triangleIndex;
    singleTriangleOut.nearestCellIndex = nearestCell;
    singleTriangleOut.vertexCellIndices = triangle.vertexIndices;
    const std::array<core::Vector3Double, 3U> vertexDirections{
        grid.cellDirections[triangle.vertexIndices[0U]],
        grid.cellDirections[triangle.vertexIndices[1U]],
        grid.cellDirections[triangle.vertexIndices[2U]],
    };
    singleTriangleOut.edgeNormalZero = core::computeCrossProduct(vertexDirections[0U], vertexDirections[1U]);
    singleTriangleOut.edgeNormalOne = core::computeCrossProduct(vertexDirections[1U], vertexDirections[2U]);
    singleTriangleOut.edgeNormalTwo = core::computeCrossProduct(vertexDirections[2U], vertexDirections[0U]);
    const bool copySlopes = planetary.cellSlopeMagnitudes.size() == totalCells;
    singleTriangleOut.hasTemperatures = !planetary.cellSurfaceTemperaturesKelvin.empty();
    singleTriangleOut.hasMatteAlbedos = !planetary.cellMatteAlbedoRgb.empty();
    for (std::size_t cornerSlot = 0U; cornerSlot < 3U; ++cornerSlot) {
        const std::uint32_t vertexCell = triangle.vertexIndices[cornerSlot];
        singleTriangleOut.vertexElevations[cornerSlot] = planetary.cellElevationsMeters[vertexCell];
        singleTriangleOut.vertexHorizons[cornerSlot] = planetary.hasStratigraphy
                                                           ? planetary.cellHorizonElevationsMeters[vertexCell]
                                                           : planetary.cellElevationsMeters[vertexCell];
        if (planetary.hasPlasticDamage) {
            singleTriangleOut.vertexDamages[cornerSlot] = static_cast<double>(planetary.cellPlasticDamages[vertexCell]);
        }
        if (copySlopes) {
            singleTriangleOut.vertexSlopes[cornerSlot] = static_cast<double>(planetary.cellSlopeMagnitudes[vertexCell]);
        }
        if (planetary.hasStratigraphy) {
            singleTriangleOut.vertexStratigraphy[cornerSlot] = planetary.cellStratigraphy[vertexCell];
        }
        if (singleTriangleOut.hasTemperatures) {
            singleTriangleOut.vertexTemperaturesKelvin[cornerSlot] =
                static_cast<double>(planetary.cellSurfaceTemperaturesKelvin[vertexCell]);
        }
        if (singleTriangleOut.hasMatteAlbedos) {
            singleTriangleOut.vertexMatteAlbedoRgb[cornerSlot] = planetary.cellMatteAlbedoRgb[vertexCell];
        }
    }
    singleTriangleOut.valid = true;
}

inline void prepareRenderChartRegionImpactCraters(
    const engine::surfaceExplorer::PlanetarySurfaceRelief& planetary,
    const engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters, glm::dvec2 minimumChartMeters,
    glm::dvec2 maximumChartMeters, double sampleSpacingMeters, std::size_t sampleCount,
    simulation::crustalImpacts::RegionalImpactCraterSet& regionSetOut, std::uint32_t* hintTriangleIndexInOut = nullptr,
    engine::surfaceExplorer::SingleDelaunayTriangleRegion* singleTriangleOut = nullptr) {
    const double planarRadiusMeters = 0.5 * glm::length(maximumChartMeters - minimumChartMeters);
    const std::uint32_t optimalEndBand =
        chooseOptimalHoistedCraterEndBand(planetary, planarRadiusMeters, sampleSpacingMeters, sampleCount);
    if (optimalEndBand >= simulation::crustalImpacts::mesoscaleBandCount) {
        engine::surfaceExplorer::prepareChartRegionImpactCraters(planetary, explorer, radiusMeters, minimumChartMeters,
                                                                 maximumChartMeters, regionSetOut,
                                                                 hintTriangleIndexInOut, singleTriangleOut);
        return;
    }

    regionSetOut.valid = false;
    if (singleTriangleOut != nullptr) {
        singleTriangleOut->valid = false;
    }
    if (!planetary.grid || !(radiusMeters > 0.0)) {
        return;
    }

    const double inverseRadiusMeters = 1.0 / radiusMeters;
    const auto projectChartCorner = [&](double eastMeters, double southMeters) noexcept -> core::Vector3Double {
        const glm::dvec3 unit = glm::normalize(engine::surfaceExplorer::surfaceDirectionToWorld(
            explorer, {eastMeters * inverseRadiusMeters, 1.0, southMeters * inverseRadiusMeters}));
        return {unit.x, unit.y, unit.z};
    };

    const glm::dvec2 centerChartMeters = 0.5 * (minimumChartMeters + maximumChartMeters);
    const core::Vector3Double centerDirection = projectChartCorner(centerChartMeters.x, centerChartMeters.y);
    const std::array<core::Vector3Double, 4U> boundaryDirections{
        projectChartCorner(minimumChartMeters.x, minimumChartMeters.y),
        projectChartCorner(maximumChartMeters.x, minimumChartMeters.y),
        projectChartCorner(minimumChartMeters.x, maximumChartMeters.y),
        projectChartCorner(maximumChartMeters.x, maximumChartMeters.y),
    };

    std::uint32_t localHint =
        hintTriangleIndexInOut != nullptr ? *hintTriangleIndexInOut : std::numeric_limits<std::uint32_t>::max();
    const auto centerLocation = ::derivean::world::voronoiSphere::locateDelaunayBarycentricWithHint(
        *planetary.grid, centerDirection, localHint);
    if (hintTriangleIndexInOut != nullptr) {
        *hintTriangleIndexInOut = centerLocation.triangleIndex;
    }
    if (singleTriangleOut != nullptr) {
        populateConvexSingleTriangleFastPath(planetary, centerLocation, boundaryDirections, *singleTriangleOut);
    }
    if (!planetary.hasImpactCraters || !planetary.impactCatalog || !planetary.impactSpatialIndex ||
        !planetary.impactSpatialIndex->hasAnyActiveCraters) {
        return;
    }

    double maximumArcMeters = planarRadiusMeters;
    for (const core::Vector3Double& corner : boundaryDirections) {
        const double deltaX = corner.coordinateX - centerDirection.coordinateX;
        const double deltaY = corner.coordinateY - centerDirection.coordinateY;
        const double deltaZ = corner.coordinateZ - centerDirection.coordinateZ;
        const double chordLength = std::sqrt(deltaX * deltaX + deltaY * deltaY + deltaZ * deltaZ);
        maximumArcMeters = std::max(maximumArcMeters, 2.0 * radiusMeters * std::asin(std::min(0.5 * chordLength, 1.0)));
    }
    const std::uint32_t refinedEndBand =
        chooseOptimalHoistedCraterEndBand(planetary, maximumArcMeters * 1.02, sampleSpacingMeters, sampleCount);
    simulation::crustalImpacts::prepareRegionalImpactCraterSet(
        *planetary.grid, *planetary.impactCatalog, *planetary.impactSpatialIndex, centerDirection,
        maximumArcMeters * 1.02, boundaryDirections, centerLocation.nearestCellIndex, regionSetOut, refinedEndBand);
}

} // namespace derivean::render::world
