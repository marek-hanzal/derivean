#pragma once

#include "planet-columns/schema/PlanetColumns.hpp"
#include "planetary-autopsy/PlanetaryAutopsyTypes.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/fn/SphericalTangentFrame.hpp"
#include "surface-relief/schema/PlanetarySurfaceRelief.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "surface-volumetric-terrain/fn/EvaluateVolumetricTerrainMatter.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricColumnPrepare.hpp"
#include "surface-volumetric-terrain/fn/SampleVolumetricTerrainColumn.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainBrickMesh.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainColumnGrid.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <limits>
#include <numbers>
#include <vector>

namespace derivean::engine::test::planetaryAutopsy {

[[nodiscard]] RadialStampAndSpikeMetrics computeRadialStampAndSpikeMetrics(
    const simulation::planetColumns::PlanetColumns& columns, const surfaceExplorer::PlanetarySurfaceRelief& relief);

[[nodiscard]] ThreeBandTerrainAuditMetrics computeThreeBandTerrainAuditMetrics(
    const simulation::planetColumns::PlanetColumns& columns, const surfaceExplorer::SurfaceRelief& surfaceRelief,
    core::WorkQueue* workQueue);

namespace detail {

[[nodiscard]] inline surfaceExplorer::SurfaceExplorer makeAutopsyExplorerAtDirection(
    const glm::dvec3& directionUnit, double gradientEast = 0.0, double gradientNorth = 0.0) noexcept {
    surfaceExplorer::SurfaceExplorer explorer{};
    explorer.up = glm::normalize(directionUnit);
    glm::dvec3 eastAxis{};
    glm::dvec3 northAxis{};
    surfaceExplorer::detail::computeSphericalEastNorthAxes(explorer.up, eastAxis, northAxis);
    const double gradientMagnitude = std::hypot(gradientEast, gradientNorth);
    if (gradientMagnitude > 1.0e-5) {
        const glm::dvec3 upslopeUnit =
            (gradientEast / gradientMagnitude) * eastAxis + (gradientNorth / gradientMagnitude) * northAxis;
        explorer.east = glm::normalize(upslopeUnit);
        explorer.south = glm::normalize(glm::cross(explorer.east, explorer.up));
    } else {
        explorer.east = eastAxis;
        explorer.south = -northAxis;
    }
    return explorer;
}

// Checks whether a Dual Contouring cell stencil (center plus +-voxelSpacing corners) lies completely outside an
// intentional narrow sub-voxel crack/crevasse so mudcrack wall cells are distinguished from smooth-slope stairs.
[[nodiscard]] inline bool isSmoothVolumetricRegolithStencil(
    const surfaceVolumetricTerrain::VolumetricTerrainColumnGrid& columnGrid, glm::dvec2 chartPositionMeters,
    double stencilRadiusMeters) noexcept {
    const auto isColumnSmooth = [&](glm::dvec2 probePositionMeters) noexcept {
        const auto column =
            surfaceVolumetricTerrain::interpolateVolumetricTerrainColumn(columnGrid, probePositionMeters);
        const auto prepared = surfaceVolumetricTerrain::detail::prepareVolumetricColumn(column);
        return prepared.clayCrackCarveDepthMeters < 1.0e-3 && prepared.glacierCrevasseFraction < 1.0e-3;
    };
    return isColumnSmooth(chartPositionMeters) &&
           isColumnSmooth({chartPositionMeters.x - stencilRadiusMeters, chartPositionMeters.y - stencilRadiusMeters}) &&
           isColumnSmooth({chartPositionMeters.x + stencilRadiusMeters, chartPositionMeters.y - stencilRadiusMeters}) &&
           isColumnSmooth({chartPositionMeters.x - stencilRadiusMeters, chartPositionMeters.y + stencilRadiusMeters}) &&
           isColumnSmooth({chartPositionMeters.x + stencilRadiusMeters, chartPositionMeters.y + stencilRadiusMeters});
}

[[nodiscard]] inline bool sampleVolumetricBrickMeshElevationAtPoint(
    const surfaceVolumetricTerrain::VolumetricTerrainBrickMesh& mesh, double eastMeters, double southMeters,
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

inline void evaluateTransectTerraceAndStairSpectrum(const std::vector<double>& transectElevations,
                                                    const std::vector<std::uint8_t>& transectSmoothMask,
                                                    double transectLengthMeters, double surfaceVoxelSizeMeters,
                                                    ThreeBandTerrainAuditMetrics& metricsInOut) {
    if (transectElevations.size() < 16U || transectSmoothMask.size() != transectElevations.size()) {
        return;
    }
    const double totalSpan = std::abs(transectElevations.back() - transectElevations.front());
    metricsInOut.smoothSlopeGradient = totalSpan / std::max(transectLengthMeters, 1.0);
    const double riserThresholdMeters = 0.5 * surfaceVoxelSizeMeters;
    std::vector<double> secondDifferences;
    secondDifferences.reserve(transectElevations.size() - 2U);
    double maximumAbsoluteSecondDifference = 0.0;
    bool previousFlat = false;
    for (std::size_t index = 1U; index + 1U < transectElevations.size(); ++index) {
        const bool isSmoothTriplet = transectSmoothMask[index - 1U] != 0U && transectSmoothMask[index] != 0U &&
                                     transectSmoothMask[index + 1U] != 0U;
        if (!isSmoothTriplet) {
            previousFlat = false;
            continue;
        }
        ++metricsInOut.bandASmoothTransectSampleCount;
        const double firstStep = transectElevations[index] - transectElevations[index - 1U];
        const double secondStep = transectElevations[index + 1U] - transectElevations[index];
        const double secondDifference = secondStep - firstStep;
        secondDifferences.push_back(secondDifference);
        maximumAbsoluteSecondDifference = std::max(maximumAbsoluteSecondDifference, std::abs(secondDifference));
        const bool isFlat = std::abs(firstStep) < 1.0e-3 && totalSpan > 0.5;
        if (previousFlat && std::abs(secondStep) > riserThresholdMeters) {
            ++metricsInOut.bandAVoxelStairCount;
        }
        if (std::abs(secondDifference) > riserThresholdMeters && std::abs(firstStep) < 0.015 && totalSpan > 0.5) {
            ++metricsInOut.bandAContourTerraceStepCount;
        }
        previousFlat = isFlat;
    }
    if (secondDifferences.size() < 12U || maximumAbsoluteSecondDifference < 1.0e-3) {
        metricsInOut.bandASecondDifferencePeriodicPeakRatio = 1.0;
        return;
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

void populateIsolatedSpikeAuditWithBorehole(const simulation::planetColumns::PlanetColumns& columns,
                                            RadialStampAndSpikeMetrics& metricsInOut);

void populateBandABAndBandBCSeamMetrics(const simulation::planetColumns::PlanetColumns& columns,
                                        const surfaceExplorer::SurfaceRelief& surfaceRelief,
                                        double referenceSeaLevelMeters, core::WorkQueue* workQueue,
                                        ThreeBandTerrainAuditMetrics& metricsInOut);

} // namespace detail

} // namespace derivean::engine::test::planetaryAutopsy
