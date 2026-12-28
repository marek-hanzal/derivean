#include "planetary-autopsy/PlanetaryArtifactDetectors.hpp"

#include "geography/fn/GeographicCoordinates.hpp"
#include "planetary-autopsy/PlanetaryMorphometryMetrics.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/SphericalTangentFrame.hpp"
#include "surface-volumetric-terrain/fn/BuildVolumetricTerrainBrick.hpp"
#include "surface-volumetric-terrain/fn/EvaluateVolumetricTerrainMatter.hpp"
#include "surface-volumetric-terrain/fn/PlanVolumetricTerrainBricks.hpp"
#include "surface-volumetric-terrain/fn/SampleVolumetricTerrainColumn.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <limits>
#include <numbers>
#include <utility>
#include <vector>

namespace derivean::engine::test::planetaryAutopsy {

ThreeBandTerrainAuditMetrics computeThreeBandTerrainAuditMetrics(
    const simulation::planetColumns::PlanetColumns& columns, const surfaceExplorer::SurfaceRelief& surfaceRelief,
    core::WorkQueue* workQueue) {
    ThreeBandTerrainAuditMetrics metrics{};
    if (!columns.grid || !surfaceRelief.planetaryCells || columns.columnCount() == 0U) {
        return metrics;
    }
    const auto& grid = *columns.grid;
    const auto& planetary = *surfaceRelief.planetaryCells;
    const std::uint32_t cellCount = columns.columnCount();
    const double planetRadiusMeters = std::max(planetary.referenceRadiusMeters, grid.planetRadiusMeters);
    const double seaLevelMeters = resolveAutopsyReferenceSeaLevelMeters(planetary);

    std::uint32_t mountainPeakCell = 0U;
    double bestPeakElevation = -1.0e12;
    std::uint32_t outcropCell = 0U;
    double bestOutcropScore = -1.0e12;
    const bool hasReliefSlope =
        planetary.processFields.valid && planetary.processFields.cellTopographicReliefSlope.size() == cellCount;
    std::vector<std::pair<double, std::uint32_t>> slopeCandidates;
    slopeCandidates.reserve(cellCount / 4U);

    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double relativeElevation = columns.elevationMeters[cellIndex] - seaLevelMeters;
        const double waterDepth = planetary.hasAuthoritativeSurfaceWater
                                      ? static_cast<double>(planetary.hydrosphere.cellWaterDepthMeters[cellIndex])
                                      : 0.0;
        if (waterDepth > 0.05 || relativeElevation < 40.0) {
            continue;
        }
        const double slope =
            hasReliefSlope ? static_cast<double>(planetary.processFields.cellTopographicReliefSlope[cellIndex]) : 0.02;
        const double latitude = std::abs(
            simulation::sphere::computeGeographicCoordinatesDegrees(grid.cellDirections[cellIndex]).latitudeDegrees);
        if (latitude < 65.0 && relativeElevation > bestPeakElevation) {
            bestPeakElevation = relativeElevation;
            mountainPeakCell = cellIndex;
        }
        if (latitude < 60.0 && relativeElevation > 80.0 && relativeElevation < 2'400.0) {
            const double smoothScore =
                100.0 - std::abs(slope - 0.06) * 1500.0 - columns.brittleDamage[cellIndex] * 10.0;
            slopeCandidates.emplace_back(smoothScore, cellIndex);
        }
        if (latitude < 60.0 && relativeElevation > 350.0 && relativeElevation < 2'600.0) {
            const double outcropScore = slope * 8000.0 + columns.brittleDamage[cellIndex] * 600.0 +
                                        static_cast<double>(columns.stratigraphy.activeUnitCount[cellIndex]) * 25.0;
            if (outcropScore > bestOutcropScore) {
                bestOutcropScore = outcropScore;
                outcropCell = cellIndex;
            }
        }
    }
    std::ranges::sort(slopeCandidates, [](const auto& first, const auto& second) {
        return first.first > second.first;
    });

    const auto recordSite = [&](std::uint32_t cellIndex, double& latitudeOut, double& longitudeOut,
                                double& elevationOut, glm::dvec3& directionOut) {
        const auto& direction = grid.cellDirections[cellIndex];
        const auto geographic = simulation::sphere::computeGeographicCoordinatesDegrees(direction);
        latitudeOut = geographic.latitudeDegrees;
        longitudeOut = geographic.longitudeDegrees;
        elevationOut = columns.elevationMeters[cellIndex] - seaLevelMeters;
        directionOut = glm::normalize(glm::dvec3{direction.coordinateX, direction.coordinateY, direction.coordinateZ});
    };
    recordSite(mountainPeakCell, metrics.mountainPeakLatitudeDegrees, metrics.mountainPeakLongitudeDegrees,
               metrics.mountainPeakElevationMeters, metrics.mountainPeakDirectionUnit);
    recordSite(outcropCell, metrics.outcropLatitudeDegrees, metrics.outcropLongitudeDegrees,
               metrics.outcropElevationMeters, metrics.outcropDirectionUnit);

    // Probe flanks around mountainPeakCell (warm regional cache) plus top dry cells at 256 m scale to land on a
    // genuine 0.04..0.14 smooth hillside (vertical span > 0.5 m across 15 m at LOD 0).
    glm::dvec3 smoothSlopeDirection = metrics.mountainPeakDirectionUnit;
    double smoothGradientEast = 0.0;
    double smoothGradientNorth = 0.0;
    double bestLocalScore = -1.0e12;
    const auto considerSmoothDirection = [&](const glm::dvec3& candidateDirection, double damagePenalty) {
        const surfaceExplorer::SurfaceExplorer probeExplorer =
            detail::makeAutopsyExplorerAtDirection(candidateDirection);
        std::uint32_t hintTriangle = surfaceExplorer::invalidDelaunayTriangleHint;
        const auto centerSample = surfaceVolumetricTerrain::sampleVolumetricTerrainColumn(
            probeExplorer, planetary, planetRadiusMeters, {0.0, 0.0}, hintTriangle, 256.0, 1.0, nullptr, nullptr,
            &surfaceRelief);
        if (centerSample.hasWater || centerSample.solidBedElevationMeters - seaLevelMeters < 50.0) {
            return;
        }
        const auto eastSample = surfaceVolumetricTerrain::sampleVolumetricTerrainColumn(
            probeExplorer, planetary, planetRadiusMeters, {64.0, 0.0}, hintTriangle, 256.0, 1.0, nullptr, nullptr,
            &surfaceRelief);
        const auto northSample = surfaceVolumetricTerrain::sampleVolumetricTerrainColumn(
            probeExplorer, planetary, planetRadiusMeters, {0.0, -64.0}, hintTriangle, 256.0, 1.0, nullptr, nullptr,
            &surfaceRelief);
        const double candidateEast = (eastSample.solidBedElevationMeters - centerSample.solidBedElevationMeters) / 64.0;
        const double candidateNorth =
            (northSample.solidBedElevationMeters - centerSample.solidBedElevationMeters) / 64.0;
        const double magnitude = std::hypot(candidateEast, candidateNorth);
        const auto preparedCenter = surfaceVolumetricTerrain::detail::prepareVolumetricColumn(centerSample);
        const bool inSmoothRange = magnitude >= 0.035 && magnitude <= 0.14;
        const double smoothBonus =
            (inSmoothRange && preparedCenter.fractureActivity < 1.0e-3 && preparedCenter.talusWeight < 1.0e-3) ? 20.0
                                                                                                               : 0.0;
        const double localScore =
            smoothBonus + (inSmoothRange ? (100.0 - std::abs(magnitude - 0.075) * 500.0 - damagePenalty)
                                         : (magnitude < 0.035 ? (magnitude * 500.0) : (60.0 - magnitude * 150.0)));
        if (localScore > bestLocalScore) {
            bestLocalScore = localScore;
            smoothSlopeDirection = glm::normalize(candidateDirection);
            smoothGradientEast = candidateEast;
            smoothGradientNorth = candidateNorth;
            const auto geographic = simulation::sphere::computeGeographicCoordinatesDegrees(
                {smoothSlopeDirection.x, smoothSlopeDirection.y, smoothSlopeDirection.z});
            metrics.smoothSlopeLatitudeDegrees = geographic.latitudeDegrees;
            metrics.smoothSlopeLongitudeDegrees = geographic.longitudeDegrees;
            metrics.smoothSlopeElevationMeters = centerSample.solidBedElevationMeters - seaLevelMeters;
        }
    };
    const surfaceExplorer::SurfaceExplorer peakFrame =
        detail::makeAutopsyExplorerAtDirection(metrics.mountainPeakDirectionUnit);
    for (const double offsetMeters : {-1'200.0, -400.0, 400.0, 1'200.0}) {
        considerSmoothDirection(
            metrics.mountainPeakDirectionUnit + (offsetMeters / planetRadiusMeters) * peakFrame.east, 0.0);
        considerSmoothDirection(
            metrics.mountainPeakDirectionUnit + (offsetMeters / planetRadiusMeters) * peakFrame.south, 0.0);
    }
    const std::size_t probeCount = std::min<std::size_t>(slopeCandidates.size(), 6U);
    for (std::size_t candidateIndex = 0U; candidateIndex < probeCount; ++candidateIndex) {
        const std::uint32_t candidateCell = slopeCandidates[candidateIndex].second;
        const auto& rawDirection = grid.cellDirections[candidateCell];
        considerSmoothDirection({rawDirection.coordinateX, rawDirection.coordinateY, rawDirection.coordinateZ},
                                columns.brittleDamage[candidateCell] * 5.0);
    }

    const surfaceExplorer::SurfaceExplorer smoothExplorer =
        detail::makeAutopsyExplorerAtDirection(smoothSlopeDirection, smoothGradientEast, smoothGradientNorth);
    constexpr std::uint32_t levelZeroBrickEdgeMeters = 4U;
    constexpr double levelZeroVoxelSizeMeters = 0.25;
    constexpr std::uint32_t transectBrickCount = 4U;
    std::vector<surfaceVolumetricTerrain::VolumetricTerrainColumnGrid> builtGrids;
    std::vector<surfaceVolumetricTerrain::VolumetricTerrainBrickMesh> builtBricks;
    builtGrids.reserve(transectBrickCount);
    for (std::uint32_t brickOffset = 0U; brickOffset < transectBrickCount; ++brickOffset) {
        const auto originEast = static_cast<std::int32_t>(brickOffset * levelZeroBrickEdgeMeters);
        const auto bandAGrid = surfaceVolumetricTerrain::sampleVolumetricTerrainColumnGrid(
            smoothExplorer, planetary, planetRadiusMeters, originEast, 0, levelZeroBrickEdgeMeters, &surfaceRelief);
        const auto plannedBricks = surfaceVolumetricTerrain::planVolumetricTerrainBricksFromColumnGrid(bandAGrid);
        for (const auto& brickKey : plannedBricks) {
            const auto brickMesh = surfaceVolumetricTerrain::buildVolumetricTerrainBrickMesh(bandAGrid, brickKey);
            for (const auto& vertex : brickMesh.vertices) {
                const glm::dvec2 vertexHorizontal{static_cast<double>(vertex.positionChartMeters.x),
                                                  static_cast<double>(vertex.positionChartMeters.z)};
                if (!detail::isSmoothVolumetricRegolithStencil(bandAGrid, vertexHorizontal, levelZeroVoxelSizeMeters)) {
                    continue;
                }
                const auto column =
                    surfaceVolumetricTerrain::interpolateVolumetricTerrainColumn(bandAGrid, vertexHorizontal);
                ++metrics.bandASmoothVertexCount;
                const double isosurfaceResidualMeters =
                    std::abs(surfaceVolumetricTerrain::evaluateVolumetricTerrainSignedDistanceMeters(
                        column, glm::dvec3(vertex.positionChartMeters)));
                metrics.bandASmoothSlopeMaximumResidualMeters =
                    std::max(metrics.bandASmoothSlopeMaximumResidualMeters, isosurfaceResidualMeters);
            }
            builtBricks.push_back(brickMesh);
        }
        builtGrids.push_back(bandAGrid);
    }

    constexpr std::uint32_t transectSamples = 64U;
    constexpr double transectLengthMeters = 15.0;
    std::vector<double> transectElevations;
    std::vector<std::uint8_t> transectSmoothMask;
    transectElevations.reserve(transectSamples);
    transectSmoothMask.reserve(transectSamples);
    for (std::uint32_t sampleIndex = 0U; sampleIndex < transectSamples; ++sampleIndex) {
        const double eastMeters =
            0.5 + (transectLengthMeters * static_cast<double>(sampleIndex)) / static_cast<double>(transectSamples - 1U);
        double sampledElevation = 0.0;
        bool hit = false;
        for (const auto& brickMesh : builtBricks) {
            double candidateElevation = 0.0;
            if (detail::sampleVolumetricBrickMeshElevationAtPoint(brickMesh, eastMeters, 2.0, candidateElevation)) {
                sampledElevation = hit ? std::max(sampledElevation, candidateElevation) : candidateElevation;
                hit = true;
            }
        }
        if (hit) {
            const auto gridIndex = std::min<std::size_t>(
                static_cast<std::size_t>(eastMeters / static_cast<double>(levelZeroBrickEdgeMeters)),
                builtGrids.size() - 1U);
            transectElevations.push_back(sampledElevation);
            transectSmoothMask.push_back(detail::isSmoothVolumetricRegolithStencil(
                                             builtGrids[gridIndex], {eastMeters, 2.0}, levelZeroVoxelSizeMeters)
                                             ? 1U
                                             : 0U);
        }
    }
    detail::evaluateTransectTerraceAndStairSpectrum(transectElevations, transectSmoothMask, transectLengthMeters,
                                                    levelZeroVoxelSizeMeters, metrics);
    detail::populateBandABAndBandBCSeamMetrics(columns, surfaceRelief, seaLevelMeters, workQueue, metrics);
    return metrics;
}

} // namespace derivean::engine::test::planetaryAutopsy
