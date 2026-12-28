#include "planetary-autopsy/PlanetaryMorphometryMetrics.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "surface-relief/fn/SphericalTangentFrame.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <numbers>
#include <span>
#include <vector>

namespace derivean::engine::test::planetaryAutopsy {
namespace {

struct CoherenceSummary {
    double meanCoherence = 0.0;
    double medianCoherence = 0.0;
    std::uint32_t sampleCount = 0U;
};

[[nodiscard]] glm::dvec3 toVectorThree(const core::Vector3Double& vector) noexcept {
    return {vector.coordinateX, vector.coordinateY, vector.coordinateZ};
}

[[nodiscard]] std::vector<glm::dvec3> computeSphericalTangentGradients(
    const world::voronoiSphere::VoronoiSphereGrid& grid, std::span<const double> fieldValues) {
    const std::uint32_t cellCount = grid.totalCellCount;
    std::vector<glm::dvec3> gradients(cellCount, glm::dvec3{0.0, 0.0, 0.0});
    if (fieldValues.size() != cellCount) {
        return gradients;
    }
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const glm::dvec3 center = toVectorThree(grid.cellDirections[cellIndex]);
        const glm::dvec3 east = toVectorThree(grid.cellEastTangents[cellIndex]);
        const glm::dvec3 north = toVectorThree(grid.cellNorthTangents[cellIndex]);
        double eastEast = 0.0, eastNorth = 0.0, northNorth = 0.0, rightHandSideEast = 0.0, rightHandSideNorth = 0.0;
        for (std::uint8_t slot = 0U; slot < grid.cellPolygonVertexCounts[cellIndex]; ++slot) {
            const auto& edge = grid.edges[grid.cellIncidentEdgeIndices[cellIndex][slot]];
            const std::uint32_t neighbor =
                edge.firstCellIndex == cellIndex ? edge.secondCellIndex : edge.firstCellIndex;
            if (neighbor >= cellCount) {
                continue;
            }
            const glm::dvec3 offset = (toVectorThree(grid.cellDirections[neighbor]) - center) * grid.planetRadiusMeters;
            const double deltaEast = glm::dot(offset, east);
            const double deltaNorth = glm::dot(offset, north);
            const double weight = edge.edgeLengthMeters / std::max(edge.centerDistanceMeters, 1.0);
            const double deltaValue = fieldValues[neighbor] - fieldValues[cellIndex];
            eastEast += weight * deltaEast * deltaEast;
            eastNorth += weight * deltaEast * deltaNorth;
            northNorth += weight * deltaNorth * deltaNorth;
            rightHandSideEast += weight * deltaEast * deltaValue;
            rightHandSideNorth += weight * deltaNorth * deltaValue;
        }
        const double determinant = eastEast * northNorth - eastNorth * eastNorth;
        if (determinant > 1.0e-18) {
            const double inverseDeterminant = 1.0 / determinant;
            gradients[cellIndex] =
                ((northNorth * rightHandSideEast - eastNorth * rightHandSideNorth) * inverseDeterminant) * east +
                ((eastEast * rightHandSideNorth - eastNorth * rightHandSideEast) * inverseDeterminant) * north;
        }
    }
    return gradients;
}

void gatherTwoRingNeighborhood(const world::voronoiSphere::VoronoiSphereGrid& grid, std::uint32_t cellIndex,
                               std::vector<std::uint32_t>& neighborhoodOut) {
    neighborhoodOut.clear();
    neighborhoodOut.push_back(cellIndex);
    for (std::uint8_t firstSlot = 0U; firstSlot < grid.cellPolygonVertexCounts[cellIndex]; ++firstSlot) {
        const auto& edge = grid.edges[grid.cellIncidentEdgeIndices[cellIndex][firstSlot]];
        const std::uint32_t firstNeighbor =
            edge.firstCellIndex == cellIndex ? edge.secondCellIndex : edge.firstCellIndex;
        if (firstNeighbor >= grid.totalCellCount) {
            continue;
        }
        neighborhoodOut.push_back(firstNeighbor);
        for (std::uint8_t secondSlot = 0U; secondSlot < grid.cellPolygonVertexCounts[firstNeighbor]; ++secondSlot) {
            const auto& secondEdge = grid.edges[grid.cellIncidentEdgeIndices[firstNeighbor][secondSlot]];
            const std::uint32_t secondNeighbor =
                secondEdge.firstCellIndex == firstNeighbor ? secondEdge.secondCellIndex : secondEdge.firstCellIndex;
            if (secondNeighbor < grid.totalCellCount) {
                neighborhoodOut.push_back(secondNeighbor);
            }
        }
    }
    std::ranges::sort(neighborhoodOut);
    neighborhoodOut.erase(std::unique(neighborhoodOut.begin(), neighborhoodOut.end()), neighborhoodOut.end());
}

[[nodiscard]] CoherenceSummary evaluateMaskedStructureTensorCoherence(
    const world::voronoiSphere::VoronoiSphereGrid& grid, const std::vector<glm::dvec3>& tangentGradients,
    const std::vector<std::uint8_t>& activeMask, double gaussianRadiusMeters) {
    const double inverseTwoSigmaSquared = 1.0 / std::max(2.0 * gaussianRadiusMeters * gaussianRadiusMeters, 1.0);
    std::vector<double> coherenceValues;
    std::vector<std::uint32_t> neighborhood;
    coherenceValues.reserve(grid.totalCellCount / 4U);
    neighborhood.reserve(32U);
    for (std::uint32_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
        if (activeMask[cellIndex] == 0U) {
            continue;
        }
        gatherTwoRingNeighborhood(grid, cellIndex, neighborhood);
        const glm::dvec3 center = toVectorThree(grid.cellDirections[cellIndex]);
        const glm::dvec3 east = toVectorThree(grid.cellEastTangents[cellIndex]);
        const glm::dvec3 north = toVectorThree(grid.cellNorthTangents[cellIndex]);
        double tensorEastEast = 0.0, tensorEastNorth = 0.0, tensorNorthNorth = 0.0;
        for (const std::uint32_t neighborCell : neighborhood) {
            const glm::dvec3 neighborDirection = toVectorThree(grid.cellDirections[neighborCell]);
            const double chordDistance = glm::length(neighborDirection - center) * grid.planetRadiusMeters;
            const double weight = grid.cellAreasSquareMeters[neighborCell] *
                                  std::exp(-chordDistance * chordDistance * inverseTwoSigmaSquared);
            const glm::dvec3 transported = surfaceExplorer::detail::parallelTransportTangentVector(
                neighborDirection, center, tangentGradients[neighborCell]);
            const double eastComponent = glm::dot(transported, east);
            const double northComponent = glm::dot(transported, north);
            tensorEastEast += weight * eastComponent * eastComponent;
            tensorEastNorth += weight * eastComponent * northComponent;
            tensorNorthNorth += weight * northComponent * northComponent;
        }
        const double trace = tensorEastEast + tensorNorthNorth;
        if (trace > 1.0e-30) {
            coherenceValues.push_back(
                std::clamp(std::hypot(tensorEastEast - tensorNorthNorth, 2.0 * tensorEastNorth) / trace, 0.0, 1.0));
        }
    }
    CoherenceSummary summary{.sampleCount = static_cast<std::uint32_t>(coherenceValues.size())};
    if (coherenceValues.empty()) {
        return summary;
    }
    double sum = 0.0;
    for (const double value : coherenceValues) {
        sum += value;
    }
    summary.meanCoherence = sum / static_cast<double>(coherenceValues.size());
    std::ranges::sort(coherenceValues);
    summary.medianCoherence = coherenceValues[coherenceValues.size() / 2U];
    return summary;
}

[[nodiscard]] double hashUnitSignedDouble(std::uint64_t seed, std::uint32_t index) noexcept {
    std::uint64_t value = (static_cast<std::uint64_t>(index) + 0x9E3779B97F4A7C15ULL) ^ seed;
    value = (value ^ (value >> 30U)) * 0xBF58476D1CE4E5B9ULL;
    value = (value ^ (value >> 27U)) * 0x94D049BB133111EBULL;
    return (static_cast<double>((value ^ (value >> 31U)) >> 11U) * (1.0 / 9007199254740992.0)) * 2.0 - 1.0;
}

} // namespace

OrogenicRidgeCoherenceMetrics computeOrogenicRidgeCoherenceMetrics(
    const simulation::planetColumns::PlanetColumns& columns, const surfaceExplorer::PlanetarySurfaceRelief& relief) {
    if (!columns.grid || columns.columnCount() == 0U) {
        return {};
    }
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const double seaLevelMeters = resolveAutopsyReferenceSeaLevelMeters(relief);
    const double smoothingRadiusMeters =
        1.65 * std::sqrt((4.0 * std::numbers::pi * grid.planetRadiusMeters * grid.planetRadiusMeters) /
                         static_cast<double>(cellCount));
    constexpr double secondsPerMillionYears = 1.0e6 * simulation::chronology::secondsPerJulianYear;

    std::vector<double> crustAgeMillionYears(cellCount, 0.0), logStrainRates(cellCount, -18.0),
        isotropicNoiseField(cellCount, 0.0), dryLandElevations, sortedStrainRates(cellCount, -18.0);
    dryLandElevations.reserve(cellCount / 2U);
    const auto evaluateDry = [&](std::uint32_t cellIndex, double relativeElevation) noexcept {
        const double waterDepth = relief.hasAuthoritativeSurfaceWater
                                      ? static_cast<double>(relief.hydrosphere.cellWaterDepthMeters[cellIndex])
                                      : 0.0;
        return waterDepth <= 0.05 && (!relief.hasAuthoritativeSurfaceWater || relativeElevation >= -0.5);
    };
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        crustAgeMillionYears[cellIndex] = std::max(0.0, columns.crustAgeSeconds[cellIndex]) / secondsPerMillionYears;
        logStrainRates[cellIndex] = std::log10(std::max(columns.strainRatePerSecond[cellIndex], 1.0e-18));
        sortedStrainRates[cellIndex] = logStrainRates[cellIndex];
        isotropicNoiseField[cellIndex] =
            hashUnitSignedDouble(0x517CC1B727220A95ULL ^ columns.parameters.seed, cellIndex);
        const double relativeElevation = columns.elevationMeters[cellIndex] - seaLevelMeters;
        if (evaluateDry(cellIndex, relativeElevation)) {
            dryLandElevations.push_back(relativeElevation);
        }
    }
    double mountainThreshold = 1'000.0;
    if (!dryLandElevations.empty()) {
        std::ranges::sort(dryLandElevations);
        mountainThreshold = std::min(
            1'000.0,
            dryLandElevations[static_cast<std::size_t>(0.85 * static_cast<double>(dryLandElevations.size() - 1U))]);
    }
    std::ranges::sort(sortedStrainRates);
    const double strainThreshold =
        sortedStrainRates[static_cast<std::size_t>(0.85 * static_cast<double>(sortedStrainRates.size() - 1U))];
    std::vector<std::uint8_t> mountainMask(cellCount, 0U), ridgeMask(cellCount, 0U), oceanicMask(cellCount, 0U),
        strainMask(cellCount, 0U);
    const std::vector<std::uint8_t> allMask(cellCount, 1U);
    const bool hasConvergence =
        relief.processFields.valid && relief.processFields.deformation.signedConvergencePerSecond.size() == cellCount;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double relativeElevation = columns.elevationMeters[cellIndex] - seaLevelMeters;
        if (evaluateDry(cellIndex, relativeElevation) && relativeElevation >= mountainThreshold) {
            mountainMask[cellIndex] = 1U;
        }
        if (columns.felsicThicknessMeters[cellIndex] < 10'000.0) {
            oceanicMask[cellIndex] = 1U;
            if (crustAgeMillionYears[cellIndex] < 60.0 ||
                (hasConvergence &&
                 relief.processFields.deformation.signedConvergencePerSecond[cellIndex] < -1.0e-16F)) {
                ridgeMask[cellIndex] = 1U;
            }
        }
        if (logStrainRates[cellIndex] >= strainThreshold) {
            strainMask[cellIndex] = 1U;
        }
    }

    const auto evaluateField = [&](std::span<const double> fieldValues, const std::vector<std::uint8_t>& mask) {
        return evaluateMaskedStructureTensorCoherence(grid, computeSphericalTangentGradients(grid, fieldValues), mask,
                                                      smoothingRadiusMeters);
    };
    const auto elevationGradients = computeSphericalTangentGradients(grid, columns.elevationMeters);
    const auto mountainSummary =
        evaluateMaskedStructureTensorCoherence(grid, elevationGradients, mountainMask, smoothingRadiusMeters);
    const auto ridgeSummary =
        evaluateMaskedStructureTensorCoherence(grid, elevationGradients, ridgeMask, smoothingRadiusMeters);
    const auto ageSummary = evaluateField(crustAgeMillionYears, oceanicMask);
    const auto strainSummary = evaluateField(logStrainRates, strainMask);
    const auto noiseSummary = evaluateField(isotropicNoiseField, allMask);
    return OrogenicRidgeCoherenceMetrics{
        .mountainBeltMeanCoherence = mountainSummary.meanCoherence,
        .mountainBeltMedianCoherence = mountainSummary.medianCoherence,
        .mountainBeltSampleCount = mountainSummary.sampleCount,
        .spreadingRidgeMeanCoherence = ridgeSummary.meanCoherence,
        .spreadingRidgeMedianCoherence = ridgeSummary.medianCoherence,
        .spreadingRidgeSampleCount = ridgeSummary.sampleCount,
        .oceanicAgeGradientCoherence = ageSummary.meanCoherence,
        .oceanicAgeSampleCount = ageSummary.sampleCount,
        .tectonicStrainBeltCoherence = strainSummary.meanCoherence,
        .tectonicStrainSampleCount = strainSummary.sampleCount,
        .isotropicControlNoiseCoherence = noiseSummary.meanCoherence,
    };
}

} // namespace derivean::engine::test::planetaryAutopsy
