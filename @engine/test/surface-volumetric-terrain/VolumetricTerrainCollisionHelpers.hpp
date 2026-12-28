#pragma once

#include "stratified-continuum/service/StratifiedMatterVolumeTileCache.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/schema/PlanetarySurfaceRelief.hpp"
#include "surface-volumetric-terrain/VolumetricTerrainTestFixtures.hpp"
#include "surface-volumetric-terrain/fn/BuildVolumetricTerrainBrick.hpp"
#include "surface-volumetric-terrain/fn/EvaluateVolumetricTerrainMatter.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricStratifiedCoupling.hpp"
#include "surface-volumetric-terrain/fn/PlanVolumetricTerrainBricks.hpp"
#include "surface-volumetric-terrain/fn/SampleVolumetricTerrainColumn.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <limits>
#include <vector>

namespace derivean::engine::test::volumetricCollision {

struct OverhangColumnProbe {
    glm::dvec2 chartMeters{};
    double lowerFloorMeters = 0.0;
    double ceilingMeters = 0.0;
    double upperCaprockTopMeters = 0.0;
    bool found = false;
};

[[nodiscard]] inline double readExactBrickMeshTopElevationMeters(
    const surfaceExplorer::SurfaceExplorer& explorer, const surfaceExplorer::PlanetarySurfaceRelief& planetary,
    glm::dvec2 chartMeters, double cylinderFootRadiusMeters = 0.0,
    const surfaceExplorer::SurfaceRelief* liveRelief = nullptr) {
    using namespace surfaceVolumetricTerrain;
    using namespace volumetricFixtures;
    const std::int32_t minimumOriginEast =
        static_cast<std::int32_t>(std::floor((chartMeters.x - cylinderFootRadiusMeters) / 4.0)) * 4;
    const std::int32_t maximumOriginEast =
        static_cast<std::int32_t>(std::floor((chartMeters.x + cylinderFootRadiusMeters) / 4.0)) * 4;
    const std::int32_t minimumOriginSouth =
        static_cast<std::int32_t>(std::floor((chartMeters.y - cylinderFootRadiusMeters) / 4.0)) * 4;
    const std::int32_t maximumOriginSouth =
        static_cast<std::int32_t>(std::floor((chartMeters.y + cylinderFootRadiusMeters) / 4.0)) * 4;

    std::vector<glm::dvec2> probePoints{chartMeters};
    if (cylinderFootRadiusMeters > 0.0) {
        constexpr int perimeterSteps = 16;
        for (int stepIndex = 0; stepIndex < perimeterSteps; ++stepIndex) {
            const double angleRadians =
                (6.28318530717958647692 * static_cast<double>(stepIndex)) / static_cast<double>(perimeterSteps);
            probePoints.emplace_back(chartMeters.x + cylinderFootRadiusMeters * std::cos(angleRadians),
                                     chartMeters.y + cylinderFootRadiusMeters * std::sin(angleRadians));
        }
    }

    double highestElevationMeters = -std::numeric_limits<double>::infinity();
    const double radiusSquared = cylinderFootRadiusMeters * cylinderFootRadiusMeters;
    for (std::int32_t originSouth = minimumOriginSouth; originSouth <= maximumOriginSouth; originSouth += 4) {
        for (std::int32_t originEast = minimumOriginEast; originEast <= maximumOriginEast; originEast += 4) {
            const VolumetricTerrainColumnGrid grid = sampleVolumetricTerrainColumnGrid(
                explorer, planetary, testEarthRadiusMeters, originEast, originSouth, 4U, liveRelief);
            for (const VolumetricTerrainBrickKey& key : planVolumetricTerrainBricksFromColumnGrid(grid)) {
                const VolumetricTerrainBrickMesh mesh = buildVolumetricTerrainBrickMesh(grid, key);
                for (std::size_t offset = 0U; offset + 2U < mesh.triangleIndices.size(); offset += 3U) {
                    const glm::dvec3 vertexZero =
                        glm::dvec3(mesh.vertices[mesh.triangleIndices[offset]].positionChartMeters);
                    const glm::dvec3 vertexOne =
                        glm::dvec3(mesh.vertices[mesh.triangleIndices[offset + 1U]].positionChartMeters);
                    const glm::dvec3 vertexTwo =
                        glm::dvec3(mesh.vertices[mesh.triangleIndices[offset + 2U]].positionChartMeters);
                    const glm::dvec3 faceNormal = glm::cross(vertexOne - vertexZero, vertexTwo - vertexZero);
                    if (faceNormal.y <= 1.0e-8) {
                        continue;
                    }
                    if (cylinderFootRadiusMeters > 0.0) {
                        for (const glm::dvec3& corner : {vertexZero, vertexOne, vertexTwo}) {
                            const glm::dvec2 delta{corner.x - chartMeters.x, corner.z - chartMeters.y};
                            if (glm::dot(delta, delta) <= radiusSquared) {
                                highestElevationMeters = std::max(highestElevationMeters, corner.y);
                            }
                        }
                    }
                    const glm::dvec2 edgeOne{vertexOne.x - vertexZero.x, vertexOne.z - vertexZero.z};
                    const glm::dvec2 edgeTwo{vertexTwo.x - vertexZero.x, vertexTwo.z - vertexZero.z};
                    const double determinant = edgeOne.x * edgeTwo.y - edgeOne.y * edgeTwo.x;
                    if (std::abs(determinant) <= 1.0e-12) {
                        continue;
                    }
                    for (const glm::dvec2& probe : probePoints) {
                        const glm::dvec2 query{probe.x - vertexZero.x, probe.y - vertexZero.z};
                        const double weightOne = (query.x * edgeTwo.y - query.y * edgeTwo.x) / determinant;
                        const double weightTwo = (edgeOne.x * query.y - edgeOne.y * query.x) / determinant;
                        if (weightOne >= -1.0e-5 && weightTwo >= -1.0e-5 && (weightOne + weightTwo) <= 1.0 + 1.0e-5) {
                            const double hitElevation = vertexZero.y + weightOne * (vertexOne.y - vertexZero.y) +
                                                        weightTwo * (vertexTwo.y - vertexZero.y);
                            highestElevationMeters = std::max(highestElevationMeters, hitElevation);
                        }
                    }
                }
            }
        }
    }
    return highestElevationMeters;
}

[[nodiscard]] inline OverhangColumnProbe locateWalkableOverhangColumn(
    const surfaceExplorer::SurfaceExplorer& explorer, const surfaceExplorer::PlanetarySurfaceRelief& planetary,
    const surfaceExplorer::SurfaceRelief* liveRelief = nullptr) {
    using namespace surfaceVolumetricTerrain;
    using namespace volumetricFixtures;

    const auto sampleColumnAtChart = [&](const VolumetricTerrainColumnGrid& grid,
                                         glm::dvec2 chartMeters) noexcept -> VolumetricTerrainColumnContext {
        VolumetricTerrainColumnContext column = interpolateVolumetricTerrainColumn(grid, chartMeters);
        if (liveRelief != nullptr && liveRelief->stratifiedContinuumCache) {
            column.surfaceDirectionUnit = glm::normalize(surfaceExplorer::surfaceDirectionToWorld(
                explorer, {chartMeters.x / testEarthRadiusMeters, 1.0, chartMeters.y / testEarthRadiusMeters}));
            const auto overlapping = liveRelief->stratifiedContinuumCache->collectResidentTilesOverlappingChartBounds(
                explorer.east, explorer.up, explorer.south, testEarthRadiusMeters, chartMeters, chartMeters);
            column.stratifiedContinuumTiles =
                detail::resolveCoveringStratifiedTilesForDirection(overlapping, column.surfaceDirectionUnit);
        }
        return column;
    };

    const auto probeColumnInGrid = [&](const VolumetricTerrainColumnGrid& grid, glm::dvec2 chartMeters,
                                       OverhangColumnProbe& probeOut) -> bool {
        const VolumetricTerrainColumnContext column = sampleColumnAtChart(grid, chartMeters);
        const double scanStartElevationMeters = column.solidBedElevationMeters - 9.0;
        constexpr int stepCount = 360;
        constexpr double stepMeters = 18.0 / static_cast<double>(stepCount);
        std::vector<double> crossings;
        std::vector<bool> enteringAir;
        double previousDistance = evaluateVolumetricTerrainSignedDistanceMeters(
            column, {chartMeters.x, scanStartElevationMeters, chartMeters.y});
        for (int stepIndex = 1; stepIndex <= stepCount; ++stepIndex) {
            const double currentElevationMeters =
                scanStartElevationMeters + static_cast<double>(stepIndex) * stepMeters;
            const double currentDistance = evaluateVolumetricTerrainSignedDistanceMeters(
                column, {chartMeters.x, currentElevationMeters, chartMeters.y});
            if ((previousDistance < 0.0) != (currentDistance < 0.0)) {
                const double fraction = previousDistance / (previousDistance - currentDistance);
                crossings.push_back(currentElevationMeters - stepMeters + fraction * stepMeters);
                enteringAir.push_back(currentDistance >= 0.0);
            }
            previousDistance = currentDistance;
        }
        for (std::size_t crossingIndex = 0U; crossingIndex + 2U < crossings.size(); ++crossingIndex) {
            if (!enteringAir[crossingIndex] || enteringAir[crossingIndex + 1U] || !enteringAir[crossingIndex + 2U]) {
                continue;
            }
            const double cavityHeight = crossings[crossingIndex + 1U] - crossings[crossingIndex];
            const double caprockThickness = crossings[crossingIndex + 2U] - crossings[crossingIndex + 1U];
            if (cavityHeight >= 1.95 && cavityHeight <= 2.15 && caprockThickness >= 0.95) {
                probeOut.chartMeters = chartMeters;
                probeOut.lowerFloorMeters = crossings[crossingIndex];
                probeOut.ceilingMeters = crossings[crossingIndex + 1U];
                probeOut.upperCaprockTopMeters = crossings.back();
                probeOut.found = true;
                return true;
            }
        }
        return false;
    };

    OverhangColumnProbe bestProbe{};
    double bestScore = -1.0e9;
    double largestObservedCavityMeters = 0.0;
    for (std::int32_t originSouth : {-20, -16, -12, -8, -4, 0, 4, 8, 12, 16, 20}) {
        for (std::int32_t originEast : {-32, -28, -24, -20, -16, -12, -8, -4, 0, 4, 8, 12, 16, 20, 24, 28, 32}) {
            const VolumetricTerrainColumnGrid grid = sampleVolumetricTerrainColumnGrid(
                explorer, planetary, testEarthRadiusMeters, originEast, originSouth, 4U, liveRelief);
            for (int localSouth = 1; localSouth <= 7; ++localSouth) {
                for (int localEast = 1; localEast <= 7; ++localEast) {
                    const glm::dvec2 candidate{static_cast<double>(originEast) + static_cast<double>(localEast) * 0.5,
                                               static_cast<double>(originSouth) +
                                                   static_cast<double>(localSouth) * 0.5};
                    OverhangColumnProbe probe{};
                    if (!probeColumnInGrid(grid, candidate, probe)) {
                        continue;
                    }
                    const double cavityHeightMeters = probe.ceilingMeters - probe.lowerFloorMeters;
                    largestObservedCavityMeters = std::max(largestObservedCavityMeters, cavityHeightMeters);
                    if (cavityHeightMeters < 1.95 || cavityHeightMeters > 4.50 ||
                        probe.upperCaprockTopMeters - probe.ceilingMeters < 0.35) {
                        continue;
                    }
                    OverhangColumnProbe northNeighbor{};
                    OverhangColumnProbe southNeighbor{};
                    OverhangColumnProbe farSouthNeighbor{};
                    if (!probeColumnInGrid(grid, {candidate.x, candidate.y - 0.5}, northNeighbor) ||
                        northNeighbor.ceilingMeters - northNeighbor.lowerFloorMeters < 1.85 ||
                        !probeColumnInGrid(grid, {candidate.x, candidate.y + 0.5}, southNeighbor) ||
                        southNeighbor.ceilingMeters - southNeighbor.lowerFloorMeters < 1.85 ||
                        !probeColumnInGrid(grid, {candidate.x, candidate.y + 1.0}, farSouthNeighbor) ||
                        farSouthNeighbor.ceilingMeters - farSouthNeighbor.lowerFloorMeters < 1.85) {
                        continue;
                    }
                    const auto sampleSignedDistance = [&](double eastMeters, double elevationMeters,
                                                          double southMeters) noexcept {
                        const VolumetricTerrainColumnContext sampleColumn =
                            sampleColumnAtChart(grid, {eastMeters, southMeters});
                        return evaluateVolumetricTerrainSignedDistanceMeters(
                            sampleColumn, {eastMeters, elevationMeters, southMeters});
                    };
                    const double waistClearanceMeters =
                        sampleSignedDistance(candidate.x, probe.lowerFloorMeters + 0.85, candidate.y);
                    const double headClearanceMeters =
                        sampleSignedDistance(candidate.x, probe.lowerFloorMeters + 1.45, candidate.y);
                    const double outerRoofSolidSignedDistance =
                        sampleSignedDistance(candidate.x - 0.75, probe.ceilingMeters + 0.45, candidate.y);
                    if (waistClearanceMeters < 0.02 || headClearanceMeters < 0.02 ||
                        !(outerRoofSolidSignedDistance < 0.0)) {
                        continue;
                    }
                    const auto sampleFloorNormalY = [&](double sampleEastMeters,
                                                        double sampleElevationMeters) noexcept {
                        constexpr double step = 0.08;
                        const glm::dvec3 floorGradient{
                            sampleSignedDistance(sampleEastMeters + step, sampleElevationMeters, candidate.y) -
                                sampleSignedDistance(sampleEastMeters - step, sampleElevationMeters, candidate.y),
                            sampleSignedDistance(sampleEastMeters, sampleElevationMeters + step, candidate.y) -
                                sampleSignedDistance(sampleEastMeters, sampleElevationMeters - step, candidate.y),
                            sampleSignedDistance(sampleEastMeters, sampleElevationMeters, candidate.y + step) -
                                sampleSignedDistance(sampleEastMeters, sampleElevationMeters, candidate.y - step),
                        };
                        const double gradientLength = glm::length(floorGradient);
                        return gradientLength > 1.0e-8 ? (floorGradient.y / gradientLength) : 0.0;
                    };
                    const double centerFloorNormalY = sampleFloorNormalY(candidate.x, probe.lowerFloorMeters);
                    const double uphillRimClearance =
                        sampleSignedDistance(candidate.x + 0.32, probe.lowerFloorMeters + 0.14, candidate.y);
                    const double score =
                        8.0 * centerFloorNormalY + 4.0 * uphillRimClearance + 2.0 * waistClearanceMeters;
                    if (score > bestScore) {
                        bestScore = score;
                        bestProbe = probe;
                    }
                }
            }
        }
    }
    return bestProbe;
}

} // namespace derivean::engine::test::volumetricCollision
