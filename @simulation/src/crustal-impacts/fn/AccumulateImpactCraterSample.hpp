#pragma once

#include "crustal-impacts/constant/ImpactScalingConstants.hpp"
#include "crustal-impacts/fn/EvaluateImpactCraterProfile.hpp"
#include "crustal-impacts/fn/ImpactCraterScaling.hpp"
#include "crustal-impacts/schema/ImpactCraterRecord.hpp"
#include "crustal-impacts/schema/ImpactCraterSample.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::simulation::crustalImpacts {

[[nodiscard]] inline double readSimpleCraterRimFraction() noexcept {
    static const double cachedRatio = []() noexcept {
        const auto dimensions =
            computeVolumeConservingCraterDimensions(100.0, earthReferenceSurfaceGravityMetersPerSecondSquared);
        return dimensions.rimHeightMeters / (simpleCraterDepthToDiameterRatio * 100.0);
    }();
    return cachedRatio;
}

// Greedy steepest-ascent Voronoi walk starting from hintCellIndex to exact nearest Voronoi cell of unitDirection.
[[nodiscard]] inline std::uint32_t locateNearestVoronoiCellFromHint(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, const core::Vector3Double& unitDirection,
    std::uint32_t hintCellIndex) noexcept {
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    if (cellCount == 0U || hintCellIndex >= cellCount) {
        return 0U;
    }
    std::uint32_t currentCell = hintCellIndex;
    double bestDot = core::computeDotProduct(surfaceGrid.cellDirections[currentCell], unitDirection);
    for (std::uint32_t step = 0U; step < 8U; ++step) {
        std::uint32_t improvedCell = currentCell;
        const std::uint8_t neighborCount = std::min<std::uint8_t>(surfaceGrid.cellPolygonVertexCounts[currentCell], 6U);
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            const std::uint32_t neighbor = surfaceGrid.cellNeighborIndices[currentCell][slot];
            if (neighbor >= cellCount) {
                continue;
            }
            const double neighborDot = core::computeDotProduct(surfaceGrid.cellDirections[neighbor], unitDirection);
            if (neighborDot > bestDot) {
                bestDot = neighborDot;
                improvedCell = neighbor;
            }
        }
        if (improvedCell == currentCell) {
            break;
        }
        currentCell = improvedCell;
    }
    return currentCell;
}

inline void accumulateSingleCraterContribution(const ImpactCraterRecord& crater,
                                               const core::Vector3Double& queryDirection, double planetRadiusMeters,
                                               ImpactCraterSample& sampleInOut,
                                               double& weightedEjectaDepthNumeratorInOut) noexcept {
    const core::Vector3Double centerDirection{static_cast<double>(crater.centerDirectionX),
                                              static_cast<double>(crater.centerDirectionY),
                                              static_cast<double>(crater.centerDirectionZ)};
    const double deltaX = queryDirection.coordinateX - centerDirection.coordinateX;
    const double deltaY = queryDirection.coordinateY - centerDirection.coordinateY;
    const double deltaZ = queryDirection.coordinateZ - centerDirection.coordinateZ;
    const double chordSquared = deltaX * deltaX + deltaY * deltaY + deltaZ * deltaZ;

    const double rimRadiusMeters = static_cast<double>(crater.rimRadiusMeters);
    const double outerMultiple = computeEjectaOuterRadiusMultiple(static_cast<double>(crater.complexityBlend));
    const double outerRadiusMeters = rimRadiusMeters * outerMultiple;
    const double maximumArcRadians = outerRadiusMeters / planetRadiusMeters;
    if (chordSquared >= maximumArcRadians * maximumArcRadians * 1.02) {
        return;
    }

    const double chordLength = std::sqrt(chordSquared);
    const double radialDistanceMeters = chordLength < 0.05
                                            ? (planetRadiusMeters * chordLength)
                                            : (2.0 * planetRadiusMeters * std::asin(std::min(0.5 * chordLength, 1.0)));
    if (radialDistanceMeters >= outerRadiusMeters) {
        return;
    }

    const CraterProfileEvaluation profile = evaluateImpactCraterProfile(crater, radialDistanceMeters);
    sampleInOut.elevationDeltaMeters += profile.elevationDeltaMeters;
    sampleInOut.excavationDepthMeters = std::max(sampleInOut.excavationDepthMeters, profile.excavationDepthMeters);
    sampleInOut.brecciaDamageBoost = std::max(sampleInOut.brecciaDamageBoost, profile.brecciaDamageBoost);
    sampleInOut.wallTalusFraction = std::max(sampleInOut.wallTalusFraction, profile.wallTalusFraction);

    if (profile.ejectaThicknessMeters > 0.0) {
        sampleInOut.ejectaThicknessMeters += profile.ejectaThicknessMeters;
        weightedEjectaDepthNumeratorInOut +=
            profile.ejectaThicknessMeters * (0.40 * static_cast<double>(crater.excavationDepthMeters));
    }

    if (radialDistanceMeters > 1.0e-6 && profile.radialSlopeMetersPerMeter != 0.0) {
        const double centerDotQuery = core::computeDotProduct(centerDirection, queryDirection);
        const double tangentX = queryDirection.coordinateX * centerDotQuery - centerDirection.coordinateX;
        const double tangentY = queryDirection.coordinateY * centerDotQuery - centerDirection.coordinateY;
        const double tangentZ = queryDirection.coordinateZ * centerDotQuery - centerDirection.coordinateZ;
        const double tangentLengthSquared = tangentX * tangentX + tangentY * tangentY + tangentZ * tangentZ;
        if (tangentLengthSquared > 1.0e-24) {
            const double scale = profile.radialSlopeMetersPerMeter / std::sqrt(tangentLengthSquared);
            sampleInOut.tangentGradientX += tangentX * scale;
            sampleInOut.tangentGradientY += tangentY * scale;
            sampleInOut.tangentGradientZ += tangentZ * scale;
        }
    }
}

[[nodiscard]] inline ImpactCraterRecord synthesizeMesoscaleCraterRecord(
    const core::Vector3Double& centerDirection, double diameterMeters, double gravityMetersPerSecondSquared,
    double burialFillMeters, double degradationFraction, std::uint32_t ownerCellIndex) noexcept {
    const double complexityBlend = computeCraterComplexityBlend(diameterMeters, gravityMetersPerSecondSquared);
    double excavationDepthMeters = 0.0;
    double rimHeightMeters = 0.0;
    double centralUpliftHeightMeters = 0.0;
    if (!(complexityBlend > 0.0)) {
        const double totalDepthMeters = simpleCraterDepthToDiameterRatio * diameterMeters;
        rimHeightMeters = totalDepthMeters * readSimpleCraterRimFraction();
        excavationDepthMeters = totalDepthMeters - rimHeightMeters;
    } else {
        const auto dimensions = computeVolumeConservingCraterDimensions(diameterMeters, gravityMetersPerSecondSquared);
        excavationDepthMeters = dimensions.excavationDepthMeters;
        rimHeightMeters = dimensions.rimHeightMeters;
        centralUpliftHeightMeters = dimensions.centralUpliftHeightMeters;
    }

    return ImpactCraterRecord{
        .centerDirectionX = static_cast<float>(centerDirection.coordinateX),
        .centerDirectionY = static_cast<float>(centerDirection.coordinateY),
        .centerDirectionZ = static_cast<float>(centerDirection.coordinateZ),
        .rimRadiusMeters = static_cast<float>(0.5 * diameterMeters),
        .excavationDepthMeters = static_cast<float>(excavationDepthMeters),
        .rimHeightMeters = static_cast<float>(rimHeightMeters),
        .centralUpliftHeightMeters = static_cast<float>(centralUpliftHeightMeters),
        .burialFillMeters = static_cast<float>(burialFillMeters),
        .degradationFraction = static_cast<float>(degradationFraction),
        .complexityBlend = static_cast<float>(complexityBlend),
        .hostCellIndex = ownerCellIndex,
    };
}

} // namespace derivean::simulation::crustalImpacts
