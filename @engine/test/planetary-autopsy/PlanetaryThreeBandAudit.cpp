#include "planetary-autopsy/PlanetaryArtifactDetectors.hpp"

#include "geography/fn/GeographicCoordinates.hpp"
#include "planetary-autopsy/PlanetaryMorphometryMetrics.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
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
#include <vector>

namespace derivean::engine::test::planetaryAutopsy {
namespace {

[[nodiscard]] surfaceExplorer::SurfaceExplorer makeExplorerAtDirection(const glm::dvec3& directionUnit) noexcept {
    surfaceExplorer::SurfaceExplorer explorer{};
    explorer.up = glm::normalize(directionUnit);
    glm::dvec3 eastAxis{};
    glm::dvec3 northAxis{};
    surfaceExplorer::detail::computeSphericalEastNorthAxes(explorer.up, eastAxis, northAxis);
    explorer.east = eastAxis;
    explorer.south = -northAxis;
    return explorer;
}

[[nodiscard]] bool sampleBrickMeshElevationAtPoint(const surfaceVolumetricTerrain::VolumetricTerrainBrickMesh& mesh,
                                                   double eastMeters, double southMeters,
                                                   double& elevationOut) noexcept {
    const std::size_t triangleCount = mesh.triangleIndices.size() / 3U;
    bool found = false;
    double highestElevation = -std::numeric_limits<double>::infinity();
    for (std::size_t triangleIndex = 0U; triangleIndex < triangleCount; ++triangleIndex) {
        const glm::vec3 first = mesh.vertices[mesh.triangleIndices[triangleIndex * 3U]].positionChartMeters;
        const glm::vec3 second = mesh.vertices[mesh.triangleIndices[triangleIndex * 3U + 1U]].positionChartMeters;
        const glm::vec3 third = mesh.vertices[mesh.triangleIndices[triangleIndex * 3U + 2U]].positionChartMeters;
        const double denominator = static_cast<double>(second.z - third.z) * static_cast<double>(first.x - third.x) +
                                   static_cast<double>(third.x - second.x) * static_cast<double>(first.z - third.z);
        if (std::abs(denominator) < 1.0e-9) {
            continue;
        }
        const double weightFirst =
            (static_cast<double>(second.z - third.z) * (eastMeters - static_cast<double>(third.x)) +
             static_cast<double>(third.x - second.x) * (southMeters - static_cast<double>(third.z))) /
            denominator;
        const double weightSecond =
            (static_cast<double>(third.z - first.z) * (eastMeters - static_cast<double>(third.x)) +
             static_cast<double>(first.x - third.x) * (southMeters - static_cast<double>(third.z))) /
            denominator;
        const double weightThird = 1.0 - weightFirst - weightSecond;
        if (weightFirst >= -1.0e-4 && weightSecond >= -1.0e-4 && weightThird >= -1.0e-4) {
            const double elevation = weightFirst * static_cast<double>(first.y) +
                                     weightSecond * static_cast<double>(second.y) +
                                     weightThird * static_cast<double>(third.y);
            highestElevation = std::max(highestElevation, elevation);
            found = true;
        }
    }
    if (found) {
        elevationOut = highestElevation;
    }
    return found;
}

void evaluateTransectTerraceAndStairSpectrum(const std::vector<double>& transectElevations,
                                             ThreeBandTerrainAuditMetrics& metricsInOut) {
    if (transectElevations.size() < 16U) {
        return;
    }
    const double totalSpan = std::abs(transectElevations.back() - transectElevations.front());
    metricsInOut.smoothSlopeGradient = totalSpan / 15.0;
    std::vector<double> secondDifferences;
    secondDifferences.reserve(transectElevations.size() - 2U);
    bool previousFlat = false;
    for (std::size_t index = 1U; index + 1U < transectElevations.size(); ++index) {
        const double firstStep = transectElevations[index] - transectElevations[index - 1U];
        const double secondStep = transectElevations[index + 1U] - transectElevations[index];
        const double secondDifference = secondStep - firstStep;
        secondDifferences.push_back(secondDifference);
        const bool isFlat = std::abs(firstStep) < 1.0e-3 && totalSpan > 0.5;
        if (previousFlat && std::abs(secondStep) > 0.20) {
            ++metricsInOut.bandAVoxelStairCount;
        }
        if (std::abs(secondDifference) > 0.25 && std::abs(firstStep) < 0.02) {
            ++metricsInOut.bandAContourTerraceStepCount;
        }
        previousFlat = isFlat;
    }
    const std::size_t sampleCount = secondDifferences.size();
    const std::size_t maximumFrequency = sampleCount / 2U;
    double meanPower = 0.0;
    double maximumPower = 0.0;
    for (std::size_t frequency = 2U; frequency <= maximumFrequency; ++frequency) {
        double cosineSum = 0.0;
        double sineSum = 0.0;
        for (std::size_t sampleIndex = 0U; sampleIndex < sampleCount; ++sampleIndex) {
            const double phase = (2.0 * std::numbers::pi * static_cast<double>(frequency * sampleIndex)) /
                                 static_cast<double>(sampleCount);
            cosineSum += secondDifferences[sampleIndex] * std::cos(phase);
            sineSum += secondDifferences[sampleIndex] * std::sin(phase);
        }
        const double power = cosineSum * cosineSum + sineSum * sineSum;
        meanPower += power;
        maximumPower = std::max(maximumPower, power);
    }
    if (maximumFrequency > 2U && meanPower > 1.0e-12) {
        metricsInOut.bandASecondDifferencePeriodicPeakRatio =
            maximumPower / (meanPower / static_cast<double>(maximumFrequency - 1U));
    }
}

} // namespace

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

    std::uint32_t smoothSlopeCell = 0U;
    double bestSmoothScore = -1.0e12;
    std::uint32_t mountainPeakCell = 0U;
    double bestPeakElevation = -1.0e12;
    std::uint32_t outcropCell = 0U;
    double bestOutcropScore = -1.0e12;
    const bool hasReliefSlope =
        planetary.processFields.valid && planetary.processFields.cellTopographicReliefSlope.size() == cellCount;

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
        if (latitude < 60.0 && relativeElevation > 120.0 && relativeElevation < 1'600.0) {
            const double smoothScore =
                100.0 - std::abs(slope - 0.015) * 2000.0 - columns.brittleDamage[cellIndex] * 50.0;
            if (smoothScore > bestSmoothScore) {
                bestSmoothScore = smoothScore;
                smoothSlopeCell = cellIndex;
            }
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

    const auto recordSite = [&](std::uint32_t cellIndex, double& latitudeOut, double& longitudeOut,
                                double& elevationOut, glm::dvec3& directionOut) {
        const auto& direction = grid.cellDirections[cellIndex];
        const auto geographic = simulation::sphere::computeGeographicCoordinatesDegrees(direction);
        latitudeOut = geographic.latitudeDegrees;
        longitudeOut = geographic.longitudeDegrees;
        elevationOut = columns.elevationMeters[cellIndex] - seaLevelMeters;
        directionOut = glm::normalize(glm::dvec3{direction.coordinateX, direction.coordinateY, direction.coordinateZ});
    };
    glm::dvec3 smoothSlopeDirection{1.0, 0.0, 0.0};
    recordSite(smoothSlopeCell, metrics.smoothSlopeLatitudeDegrees, metrics.smoothSlopeLongitudeDegrees,
               metrics.smoothSlopeElevationMeters, smoothSlopeDirection);
    recordSite(mountainPeakCell, metrics.mountainPeakLatitudeDegrees, metrics.mountainPeakLongitudeDegrees,
               metrics.mountainPeakElevationMeters, metrics.mountainPeakDirectionUnit);
    recordSite(outcropCell, metrics.outcropLatitudeDegrees, metrics.outcropLongitudeDegrees,
               metrics.outcropElevationMeters, metrics.outcropDirectionUnit);

    const surfaceExplorer::SurfaceExplorer smoothExplorer = makeExplorerAtDirection(smoothSlopeDirection);
    const auto bandAGrid = surfaceVolumetricTerrain::sampleVolumetricTerrainColumnGrid(
        smoothExplorer, planetary, planetRadiusMeters, 0, 0, 16U, &surfaceRelief);
    const auto plannedBricks = surfaceVolumetricTerrain::planVolumetricTerrainBricksFromColumnGrid(bandAGrid);
    std::vector<surfaceVolumetricTerrain::VolumetricTerrainBrickMesh> builtBricks;
    builtBricks.reserve(plannedBricks.size());
    for (const auto& brickKey : plannedBricks) {
        const auto brickMesh = surfaceVolumetricTerrain::buildVolumetricTerrainBrickMesh(bandAGrid, brickKey);
        for (const auto& vertex : brickMesh.vertices) {
            const auto column = surfaceVolumetricTerrain::interpolateVolumetricTerrainColumn(
                bandAGrid,
                {static_cast<double>(vertex.positionChartMeters.x), static_cast<double>(vertex.positionChartMeters.z)});
            // Measure deviation from the authoritative 3D volumetric isosurface (accounting for physical snow/glacier
            // blankets when present rather than falsely treating real snowpack depth as a staircase error).
            const double isosurfaceResidualMeters =
                std::abs(surfaceVolumetricTerrain::evaluateVolumetricTerrainSignedDistanceMeters(
                    column, glm::dvec3(vertex.positionChartMeters)));
            metrics.bandASmoothSlopeMaximumResidualMeters =
                std::max(metrics.bandASmoothSlopeMaximumResidualMeters, isosurfaceResidualMeters);
        }
        builtBricks.push_back(brickMesh);
    }

    constexpr std::uint32_t transectSamples = 64U;
    std::vector<double> transectElevations;
    transectElevations.reserve(transectSamples);
    for (std::uint32_t sampleIndex = 0U; sampleIndex < transectSamples; ++sampleIndex) {
        const double eastMeters =
            0.5 + (15.0 * static_cast<double>(sampleIndex)) / static_cast<double>(transectSamples - 1U);
        double sampledElevation = 0.0;
        bool hit = false;
        for (const auto& brickMesh : builtBricks) {
            double candidateElevation = 0.0;
            if (sampleBrickMeshElevationAtPoint(brickMesh, eastMeters, 8.0, candidateElevation)) {
                sampledElevation = hit ? std::max(sampledElevation, candidateElevation) : candidateElevation;
                hit = true;
            }
        }
        if (hit) {
            transectElevations.push_back(sampledElevation);
        }
    }
    evaluateTransectTerraceAndStairSpectrum(transectElevations, metrics);
    detail::populateBandABAndBandBCSeamMetrics(columns, surfaceRelief, seaLevelMeters, workQueue, metrics);
    return metrics;
}

} // namespace derivean::engine::test::planetaryAutopsy
