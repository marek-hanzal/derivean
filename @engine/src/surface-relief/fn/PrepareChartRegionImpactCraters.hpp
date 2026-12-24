#pragma once

#include "crustal-impacts/constant/ImpactScalingConstants.hpp"
#include "crustal-impacts/fn/PrepareRegionalImpactCraterSet.hpp"
#include "crustal-impacts/schema/RegionalImpactCraterSet.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/fn/InterpolateSurfaceProcessFields.hpp"
#include "surface-relief/schema/PlanetarySurfaceRelief.hpp"
#include "surface-relief/schema/SingleDelaunayTriangleRegion.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <limits>

namespace derivean::engine::surfaceExplorer {

// Prepares a conservative RegionalImpactCraterSet (and optional convex SingleDelaunayTriangleRegion fast path)
// covering [minimumChartMeters, maximumChartMeters] so every interior sample preserves exact parity.
inline void prepareChartRegionImpactCraters(
    const PlanetarySurfaceRelief& planetary, const SurfaceExplorer& explorer, double radiusMeters,
    glm::dvec2 minimumChartMeters, glm::dvec2 maximumChartMeters,
    simulation::crustalImpacts::RegionalImpactCraterSet& regionSetOut, std::uint32_t* hintTriangleIndexInOut = nullptr,
    SingleDelaunayTriangleRegion* singleTriangleOut = nullptr,
    std::uint32_t endBandIndex = simulation::crustalImpacts::mesoscaleBandCount) {
    regionSetOut.valid = false;
    if (singleTriangleOut != nullptr) {
        singleTriangleOut->valid = false;
    }
    if (!planetary.grid || !(radiusMeters > 0.0)) {
        return;
    }

    const auto chartToWorldDirection = [&](glm::dvec2 chartMeters) noexcept -> core::Vector3Double {
        const glm::dvec2 slope = chartMeters / radiusMeters;
        const glm::dvec3 unit = glm::normalize(surfaceDirectionToWorld(explorer, {slope.x, 1.0, slope.y}));
        return {unit.x, unit.y, unit.z};
    };

    const glm::dvec2 centerChartMeters = 0.5 * (minimumChartMeters + maximumChartMeters);
    const core::Vector3Double centerDirection = chartToWorldDirection(centerChartMeters);
    const std::array<core::Vector3Double, 4U> boundaryDirections{
        chartToWorldDirection({minimumChartMeters.x, minimumChartMeters.y}),
        chartToWorldDirection({maximumChartMeters.x, minimumChartMeters.y}),
        chartToWorldDirection({minimumChartMeters.x, maximumChartMeters.y}),
        chartToWorldDirection({maximumChartMeters.x, maximumChartMeters.y}),
    };

    std::uint32_t localHint =
        hintTriangleIndexInOut != nullptr ? *hintTriangleIndexInOut : std::numeric_limits<std::uint32_t>::max();
    const auto centerLocation =
        world::voronoiSphere::locateDelaunayBarycentricWithHint(*planetary.grid, centerDirection, localHint);
    if (hintTriangleIndexInOut != nullptr) {
        *hintTriangleIndexInOut = centerLocation.triangleIndex;
    }

    // By geodesic convexity of spherical Delaunay triangles and Voronoi cells under gnomonic projection, if all 4
    // boundary corners lie strictly inside the same triangle and Voronoi cell with margin > 1e-9, every interior point
    // shares that exact triangle and nearest cell.
    if (singleTriangleOut != nullptr && planetary.interpolateDelaunay && !planetary.hasAuthoritativeMoltenSurface &&
        centerLocation.triangleIndex < planetary.grid->triangles.size() &&
        centerLocation.nearestCellIndex < planetary.grid->totalCellCount &&
        planetary.grid->cellPolygonVertexCounts.size() == planetary.grid->totalCellCount &&
        planetary.grid->cellNeighborIndices.size() == planetary.grid->totalCellCount &&
        planetary.cellElevationsMeters.size() == planetary.grid->totalCellCount &&
        (!planetary.hasPlasticDamage || planetary.cellPlasticDamages.size() == planetary.grid->totalCellCount) &&
        (!planetary.hasStratigraphy ||
         (planetary.cellHorizonElevationsMeters.size() == planetary.grid->totalCellCount &&
          planetary.cellStratigraphy.size() == planetary.grid->totalCellCount)) &&
        (planetary.cellSurfaceTemperaturesKelvin.empty() ||
         planetary.cellSurfaceTemperaturesKelvin.size() == planetary.grid->totalCellCount) &&
        (planetary.cellMatteAlbedoRgb.empty() ||
         planetary.cellMatteAlbedoRgb.size() == planetary.grid->totalCellCount)) {
        const auto& grid = *planetary.grid;
        const auto& centerTriangle = grid.triangles[centerLocation.triangleIndex];
        bool allCornersMatch = true;
        std::uint32_t cornerHint = centerLocation.triangleIndex;
        for (const auto& cornerDirection : boundaryDirections) {
            const auto cornerLocation =
                world::voronoiSphere::locateDelaunayBarycentricWithHint(grid, cornerDirection, cornerHint);
            if (cornerLocation.triangleIndex != centerLocation.triangleIndex ||
                cornerLocation.nearestCellIndex != centerLocation.nearestCellIndex) {
                allCornersMatch = false;
                break;
            }
            const double nearestDot =
                core::computeDotProduct(cornerDirection, grid.cellDirections[centerLocation.nearestCellIndex]);
            for (const std::uint32_t triangleVertex : centerTriangle.vertexIndices) {
                if (triangleVertex != centerLocation.nearestCellIndex && triangleVertex < grid.totalCellCount &&
                    nearestDot - core::computeDotProduct(cornerDirection, grid.cellDirections[triangleVertex]) <=
                        1.0e-9) {
                    allCornersMatch = false;
                    break;
                }
            }
            const std::uint8_t neighborCount =
                std::min<std::uint8_t>(grid.cellPolygonVertexCounts[centerLocation.nearestCellIndex], 6U);
            for (std::uint8_t slot = 0U; allCornersMatch && slot < neighborCount; ++slot) {
                const std::uint32_t neighbor = grid.cellNeighborIndices[centerLocation.nearestCellIndex][slot];
                if (neighbor < grid.totalCellCount &&
                    nearestDot - core::computeDotProduct(cornerDirection, grid.cellDirections[neighbor]) <= 1.0e-9) {
                    allCornersMatch = false;
                    break;
                }
            }
            if (!allCornersMatch) {
                break;
            }
        }
        if (allCornersMatch) {
            const auto& triangle = grid.triangles[centerLocation.triangleIndex];
            const std::uint32_t firstVertex = triangle.vertexIndices[0U];
            const std::uint32_t secondVertex = triangle.vertexIndices[1U];
            const std::uint32_t thirdVertex = triangle.vertexIndices[2U];
            const core::Vector3Double& vertexZero = grid.cellDirections[firstVertex];
            const core::Vector3Double& vertexOne = grid.cellDirections[secondVertex];
            const core::Vector3Double& vertexTwo = grid.cellDirections[thirdVertex];
            singleTriangleOut->triangleIndex = centerLocation.triangleIndex;
            singleTriangleOut->nearestCellIndex = centerLocation.nearestCellIndex;
            singleTriangleOut->vertexCellIndices = triangle.vertexIndices;
            singleTriangleOut->edgeNormalZero = core::computeCrossProduct(vertexZero, vertexOne);
            singleTriangleOut->edgeNormalOne = core::computeCrossProduct(vertexOne, vertexTwo);
            singleTriangleOut->edgeNormalTwo = core::computeCrossProduct(vertexTwo, vertexZero);
            singleTriangleOut->vertexElevations = {
                planetary.cellElevationsMeters[firstVertex],
                planetary.cellElevationsMeters[secondVertex],
                planetary.cellElevationsMeters[thirdVertex],
            };
            if (planetary.hasPlasticDamage) {
                singleTriangleOut->vertexDamages = {
                    static_cast<double>(planetary.cellPlasticDamages[firstVertex]),
                    static_cast<double>(planetary.cellPlasticDamages[secondVertex]),
                    static_cast<double>(planetary.cellPlasticDamages[thirdVertex]),
                };
            }
            singleTriangleOut->vertexHorizons =
                planetary.hasStratigraphy ? std::array<double, 3U>{planetary.cellHorizonElevationsMeters[firstVertex],
                                                                   planetary.cellHorizonElevationsMeters[secondVertex],
                                                                   planetary.cellHorizonElevationsMeters[thirdVertex]}
                                          : singleTriangleOut->vertexElevations;
            if (planetary.cellSlopeMagnitudes.size() == planetary.cellElevationsMeters.size()) {
                singleTriangleOut->vertexSlopes = {
                    static_cast<double>(planetary.cellSlopeMagnitudes[firstVertex]),
                    static_cast<double>(planetary.cellSlopeMagnitudes[secondVertex]),
                    static_cast<double>(planetary.cellSlopeMagnitudes[thirdVertex]),
                };
            }
            if (planetary.hasStratigraphy) {
                singleTriangleOut->vertexStratigraphy = {
                    planetary.cellStratigraphy[firstVertex],
                    planetary.cellStratigraphy[secondVertex],
                    planetary.cellStratigraphy[thirdVertex],
                };
            }
            singleTriangleOut->hasTemperatures = !planetary.cellSurfaceTemperaturesKelvin.empty();
            if (singleTriangleOut->hasTemperatures) {
                singleTriangleOut->vertexTemperaturesKelvin = {
                    static_cast<double>(planetary.cellSurfaceTemperaturesKelvin[firstVertex]),
                    static_cast<double>(planetary.cellSurfaceTemperaturesKelvin[secondVertex]),
                    static_cast<double>(planetary.cellSurfaceTemperaturesKelvin[thirdVertex]),
                };
            }
            singleTriangleOut->hasMatteAlbedos = !planetary.cellMatteAlbedoRgb.empty();
            if (singleTriangleOut->hasMatteAlbedos) {
                singleTriangleOut->vertexMatteAlbedoRgb = {
                    planetary.cellMatteAlbedoRgb[firstVertex],
                    planetary.cellMatteAlbedoRgb[secondVertex],
                    planetary.cellMatteAlbedoRgb[thirdVertex],
                };
            }
            singleTriangleOut->hasProcessSamples =
                planetary.processFields.valid && planetary.processFields.columnCount() == grid.totalCellCount;
            if (singleTriangleOut->hasProcessSamples) {
                singleTriangleOut->vertexProcessSamples = {
                    gatherSurfaceProcessCornerSample(planetary.processFields, planetary.cellPlasticDamages,
                                                     firstVertex),
                    gatherSurfaceProcessCornerSample(planetary.processFields, planetary.cellPlasticDamages,
                                                     secondVertex),
                    gatherSurfaceProcessCornerSample(planetary.processFields, planetary.cellPlasticDamages,
                                                     thirdVertex),
                };
            }
            singleTriangleOut->valid = true;
        }
    }

    if (!planetary.hasImpactCraters || !planetary.impactCatalog || !planetary.impactSpatialIndex ||
        !planetary.impactSpatialIndex->hasAnyActiveCraters) {
        return;
    }

    double maximumCornerArcMeters = 0.5 * glm::length(maximumChartMeters - minimumChartMeters);
    for (const auto& cornerDirection : boundaryDirections) {
        const double deltaX = cornerDirection.coordinateX - centerDirection.coordinateX;
        const double deltaY = cornerDirection.coordinateY - centerDirection.coordinateY;
        const double deltaZ = cornerDirection.coordinateZ - centerDirection.coordinateZ;
        const double chordLength = std::sqrt(deltaX * deltaX + deltaY * deltaY + deltaZ * deltaZ);
        const double arcMeters = 2.0 * radiusMeters * std::asin(std::min(0.5 * chordLength, 1.0));
        maximumCornerArcMeters = std::max(maximumCornerArcMeters, arcMeters);
    }

    simulation::crustalImpacts::prepareRegionalImpactCraterSet(
        *planetary.grid, *planetary.impactCatalog, *planetary.impactSpatialIndex, centerDirection,
        maximumCornerArcMeters * 1.02, boundaryDirections, centerLocation.nearestCellIndex, regionSetOut, endBandIndex);
}

} // namespace derivean::engine::surfaceExplorer
