#pragma once

#include "crustal-impacts/constant/ImpactScalingConstants.hpp"
#include "crustal-impacts/fn/EvaluateImpactCraterProfile.hpp"
#include "crustal-impacts/fn/EvaluateObliqueCraterGeometry.hpp"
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

// Evaluates a prepared oblique/grazing crater at any unit direction on the sphere via exact geodesic logarithmic map.
[[nodiscard]] inline CraterProfileEvaluation evaluatePreparedObliqueCraterAtDirection(
    const ImpactCraterRecord& crater, const PreparedObliqueCraterGeometry& geometry,
    const core::Vector3Double& queryDirection, double planetRadiusMeters, double* radialDistanceMetersOut = nullptr,
    double surfaceGravityMetersPerSecondSquared = earthReferenceSurfaceGravityMetersPerSecondSquared) noexcept {
    if (radialDistanceMetersOut != nullptr) {
        *radialDistanceMetersOut = 0.0;
    }
    if (!(geometry.outerBoundingRadiusMeters > 0.0) || !(planetRadiusMeters > 0.0)) {
        return {};
    }
    const double deltaX = queryDirection.coordinateX - geometry.centerDirection.coordinateX;
    const double deltaY = queryDirection.coordinateY - geometry.centerDirection.coordinateY;
    const double deltaZ = queryDirection.coordinateZ - geometry.centerDirection.coordinateZ;
    const double chordSquared = deltaX * deltaX + deltaY * deltaY + deltaZ * deltaZ;
    const double maximumArcRadians = geometry.outerBoundingRadiusMeters / planetRadiusMeters;
    if (chordSquared >= maximumArcRadians * maximumArcRadians * 1.02) {
        return {};
    }

    const double chordLength = std::sqrt(chordSquared);
    const double radialDistanceMeters = chordLength < 0.05
                                            ? (planetRadiusMeters * chordLength)
                                            : (2.0 * planetRadiusMeters * std::asin(std::min(0.5 * chordLength, 1.0)));
    if (radialDistanceMeters >= geometry.outerBoundingRadiusMeters) {
        return {};
    }
    if (radialDistanceMetersOut != nullptr) {
        *radialDistanceMetersOut = radialDistanceMeters;
    }

    if (!geometry.isOblique) {
        return evaluateObliqueImpactCraterProfileWithGeometry(crater, geometry, radialDistanceMeters, 0.0,
                                                              surfaceGravityMetersPerSecondSquared);
    }

    const double rawAlong = core::computeDotProduct(queryDirection, geometry.downrangeAxis);
    const double rawCross = core::computeDotProduct(queryDirection, geometry.crossrangeAxis);
    const double projectedSine = std::hypot(rawAlong, rawCross);
    double downrangeMeters = 0.0;
    double crossrangeMeters = 0.0;
    if (projectedSine > 1.0e-15) {
        const double scaleToMeters = radialDistanceMeters / projectedSine;
        downrangeMeters = rawAlong * scaleToMeters;
        crossrangeMeters = rawCross * scaleToMeters;
    }
    return evaluateObliqueImpactCraterProfileWithGeometry(crater, geometry, downrangeMeters, crossrangeMeters,
                                                          surfaceGravityMetersPerSecondSquared);
}

inline void accumulatePreparedCraterContribution(
    const ImpactCraterRecord& crater, const PreparedObliqueCraterGeometry& geometry,
    const core::Vector3Double& queryDirection, double planetRadiusMeters, ImpactCraterSample& sampleInOut,
    double& weightedEjectaDepthNumeratorInOut,
    double surfaceGravityMetersPerSecondSquared = earthReferenceSurfaceGravityMetersPerSecondSquared) noexcept {
    double radialDistanceMeters = 0.0;
    const CraterProfileEvaluation profile =
        evaluatePreparedObliqueCraterAtDirection(crater, geometry, queryDirection, planetRadiusMeters,
                                                 &radialDistanceMeters, surfaceGravityMetersPerSecondSquared);
    if (profile.elevationDeltaMeters == 0.0 && profile.brecciaDamageBoost == 0.0 && profile.wallTalusFraction == 0.0 &&
        profile.ejectaThicknessMeters == 0.0) {
        return;
    }

    sampleInOut.elevationDeltaMeters += profile.elevationDeltaMeters;
    sampleInOut.excavationDepthMeters = std::max(sampleInOut.excavationDepthMeters, profile.excavationDepthMeters);
    sampleInOut.brecciaDamageBoost = std::max(sampleInOut.brecciaDamageBoost, profile.brecciaDamageBoost);
    sampleInOut.wallTalusFraction = std::max(sampleInOut.wallTalusFraction, profile.wallTalusFraction);

    if (profile.ejectaThicknessMeters > 0.0) {
        sampleInOut.ejectaThicknessMeters += profile.ejectaThicknessMeters;
        weightedEjectaDepthNumeratorInOut +=
            profile.ejectaThicknessMeters * (0.40 * static_cast<double>(crater.excavationDepthMeters));
    }

    if (!geometry.isOblique) {
        if (radialDistanceMeters > 1.0e-6 && profile.radialSlopeMetersPerMeter != 0.0) {
            const double centerDotQuery = core::computeDotProduct(geometry.centerDirection, queryDirection);
            const double tangentX = queryDirection.coordinateX * centerDotQuery - geometry.centerDirection.coordinateX;
            const double tangentY = queryDirection.coordinateY * centerDotQuery - geometry.centerDirection.coordinateY;
            const double tangentZ = queryDirection.coordinateZ * centerDotQuery - geometry.centerDirection.coordinateZ;
            const double tangentLengthSquared = tangentX * tangentX + tangentY * tangentY + tangentZ * tangentZ;
            if (tangentLengthSquared > 1.0e-24) {
                const double scale = profile.radialSlopeMetersPerMeter / std::sqrt(tangentLengthSquared);
                sampleInOut.tangentGradientX += tangentX * scale;
                sampleInOut.tangentGradientY += tangentY * scale;
                sampleInOut.tangentGradientZ += tangentZ * scale;
            }
        }
    } else if (profile.downrangeSlopeMetersPerMeter != 0.0 || profile.crossrangeSlopeMetersPerMeter != 0.0) {
        const core::Vector3Double centerGradient =
            core::addVectors(core::scaleVector(geometry.downrangeAxis, profile.downrangeSlopeMetersPerMeter),
                             core::scaleVector(geometry.crossrangeAxis, profile.crossrangeSlopeMetersPerMeter));
        const core::Vector3Double queryGradient =
            parallelTransportTangentVector(geometry.centerDirection, queryDirection, centerGradient);
        sampleInOut.tangentGradientX += queryGradient.coordinateX;
        sampleInOut.tangentGradientY += queryGradient.coordinateY;
        sampleInOut.tangentGradientZ += queryGradient.coordinateZ;
    }
}

inline void accumulateSingleCraterContribution(
    const ImpactCraterRecord& crater, const core::Vector3Double& queryDirection, double planetRadiusMeters,
    ImpactCraterSample& sampleInOut, double& weightedEjectaDepthNumeratorInOut,
    double surfaceGravityMetersPerSecondSquared = earthReferenceSurfaceGravityMetersPerSecondSquared) noexcept {
    const double outerBoundingRadiusMeters = computeCraterMaximumBoundingRadiusMeters(crater);
    if (!(outerBoundingRadiusMeters > 0.0) || !(planetRadiusMeters > 0.0)) {
        return;
    }
    const double deltaX = queryDirection.coordinateX - static_cast<double>(crater.centerDirectionX);
    const double deltaY = queryDirection.coordinateY - static_cast<double>(crater.centerDirectionY);
    const double deltaZ = queryDirection.coordinateZ - static_cast<double>(crater.centerDirectionZ);
    const double chordSquared = deltaX * deltaX + deltaY * deltaY + deltaZ * deltaZ;
    const double maximumArcRadians = outerBoundingRadiusMeters / planetRadiusMeters;
    if (chordSquared >= maximumArcRadians * maximumArcRadians * 1.02) {
        return;
    }

    const PreparedObliqueCraterGeometry geometry = prepareObliqueCraterGeometry(crater);
    accumulatePreparedCraterContribution(crater, geometry, queryDirection, planetRadiusMeters, sampleInOut,
                                         weightedEjectaDepthNumeratorInOut, surfaceGravityMetersPerSecondSquared);
}

[[nodiscard]] inline ImpactCraterRecord synthesizeMesoscaleCraterRecord(
    const core::Vector3Double& centerDirection, double diameterMeters, double gravityMetersPerSecondSquared,
    double burialFillMeters, double degradationFraction, std::uint32_t ownerCellIndex,
    double impactAngleRadians = obliqueEjectaThresholdRadians, double impactAzimuthRadians = 0.0) noexcept {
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
        .impactAngleRadians = static_cast<float>(impactAngleRadians),
        .impactAzimuthRadians = static_cast<float>(impactAzimuthRadians),
        .hostCellIndex = ownerCellIndex,
    };
}

} // namespace derivean::simulation::crustalImpacts
