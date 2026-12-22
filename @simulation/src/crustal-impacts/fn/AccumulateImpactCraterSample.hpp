// Cohesive single-crater evaluation & sample accumulation helper (279 lines): maps geodesic sphere queries onto
// prepared oblique crater geometry, merges weighted elevation/slope/optical fields, and synthesizes mesoscale records.
#pragma once

#include "crustal-impacts/constant/ImpactScalingConstants.hpp"
#include "crustal-impacts/fn/EvaluateCraterAftermathMorphology.hpp"
#include "crustal-impacts/fn/EvaluateImpactCraterProfile.hpp"
#include "crustal-impacts/fn/EvaluateObliqueCraterGeometry.hpp"
#include "crustal-impacts/fn/ImpactCraterScaling.hpp"
#include "crustal-impacts/schema/ImpactCraterRecord.hpp"
#include "crustal-impacts/schema/ImpactCraterSample.hpp"
#include "crustal-impacts/schema/InteriorCraterFloodConstraint.hpp"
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
    double surfaceGravityMetersPerSecondSquared = earthReferenceSurfaceGravityMetersPerSecondSquared,
    bool includeAftermathMorphology = true, double positiveEjectaVolumeScale = 1.0, bool computeTangentSlopes = true,
    bool elevationOnly = false) noexcept {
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

    if (!includeAftermathMorphology && !geometry.isOblique) {
        return evaluateObliqueImpactCraterProfileWithGeometry(
            crater, geometry, radialDistanceMeters, 0.0, surfaceGravityMetersPerSecondSquared, computeTangentSlopes);
    }

    const double rawAlong = core::computeDotProduct(queryDirection, geometry.downrangeAxis);
    const double rawCross = core::computeDotProduct(queryDirection, geometry.crossrangeAxis);
    const double projectedSine = std::sqrt(rawAlong * rawAlong + rawCross * rawCross);
    if (includeAftermathMorphology && !computeTangentSlopes && !geometry.isElliptical) {
        const double inverseRim =
            geometry.inverseRimRadiusMeters > 0.0 ? geometry.inverseRimRadiusMeters : (1.0 / geometry.rimRadiusMeters);
        const double ellipticalNormalizedRadius = radialDistanceMeters * inverseRim;
        if (ellipticalNormalizedRadius >= geometry.outerMultiple) {
            return {};
        }
        double cosineAngle = 1.0;
        double sineAngle = 0.0;
        if (projectedSine > 1.0e-15 && ellipticalNormalizedRadius > 1.0e-12) {
            const double inverseProjectedSine = 1.0 / projectedSine;
            cosineAngle = rawAlong * inverseProjectedSine;
            sineAngle = rawCross * inverseProjectedSine;
        }
        return detail::evaluateCraterAftermathCoreAtPolar(crater, geometry, ellipticalNormalizedRadius, cosineAngle,
                                                          sineAngle, surfaceGravityMetersPerSecondSquared,
                                                          positiveEjectaVolumeScale, elevationOnly);
    }

    double downrangeMeters = 0.0;
    double crossrangeMeters = 0.0;
    if (projectedSine > 1.0e-15) {
        const double scaleToMeters = radialDistanceMeters / projectedSine;
        downrangeMeters = rawAlong * scaleToMeters;
        crossrangeMeters = rawCross * scaleToMeters;
    }
    if (includeAftermathMorphology) {
        return evaluateCraterAftermathProfileWithGeometry(
            crater, geometry, downrangeMeters, crossrangeMeters, surfaceGravityMetersPerSecondSquared,
            positiveEjectaVolumeScale, computeTangentSlopes, elevationOnly);
    }
    return evaluateObliqueImpactCraterProfileWithGeometry(crater, geometry, downrangeMeters, crossrangeMeters,
                                                          surfaceGravityMetersPerSecondSquared, computeTangentSlopes);
}

inline void mergeCraterProfileIntoSample(const ImpactCraterRecord& crater,
                                         const PreparedObliqueCraterGeometry& geometry,
                                         const core::Vector3Double& queryDirection,
                                         const CraterProfileEvaluation& profile, double contributionWeight,
                                         ImpactCraterSample& sampleInOut, double& weightedEjectaDepthNumeratorInOut,
                                         double maximumChannelWeight = -1.0) noexcept {
    const double resolvedMaximumWeight = maximumChannelWeight >= 0.0 ? maximumChannelWeight : contributionWeight;
    if (!(contributionWeight > 0.0) && !(resolvedMaximumWeight > 0.0)) {
        return;
    }
    sampleInOut.elevationDeltaMeters += profile.elevationDeltaMeters * contributionWeight;
    sampleInOut.excavationDepthMeters =
        std::max(sampleInOut.excavationDepthMeters, profile.excavationDepthMeters * resolvedMaximumWeight);
    sampleInOut.exposedOpticalExcavationDepthMeters =
        std::max(sampleInOut.exposedOpticalExcavationDepthMeters,
                 profile.exposedOpticalExcavationDepthMeters * resolvedMaximumWeight);
    sampleInOut.brecciaDamageBoost =
        std::max(sampleInOut.brecciaDamageBoost, profile.brecciaDamageBoost * resolvedMaximumWeight);
    sampleInOut.wallTalusFraction =
        std::max(sampleInOut.wallTalusFraction, profile.wallTalusFraction * resolvedMaximumWeight);
    sampleInOut.ejectaRayIntensity =
        std::max(sampleInOut.ejectaRayIntensity, profile.ejectaRayIntensity * resolvedMaximumWeight);
    sampleInOut.boulderCoverage =
        std::max(sampleInOut.boulderCoverage, profile.boulderCoverage * resolvedMaximumWeight);

    if (profile.ejectaThicknessMeters > 0.0) {
        const double weightedEjecta = profile.ejectaThicknessMeters * contributionWeight;
        sampleInOut.ejectaThicknessMeters += weightedEjecta;
        weightedEjectaDepthNumeratorInOut +=
            weightedEjecta * (0.40 * static_cast<double>(crater.excavationDepthMeters));
    }

    if (profile.downrangeSlopeMetersPerMeter != 0.0 || profile.crossrangeSlopeMetersPerMeter != 0.0) {
        const core::Vector3Double centerGradient =
            core::addVectors(core::scaleVector(geometry.downrangeAxis, profile.downrangeSlopeMetersPerMeter),
                             core::scaleVector(geometry.crossrangeAxis, profile.crossrangeSlopeMetersPerMeter));
        const core::Vector3Double queryGradient =
            parallelTransportTangentVector(geometry.centerDirection, queryDirection, centerGradient);
        sampleInOut.tangentGradientX += queryGradient.coordinateX * contributionWeight;
        sampleInOut.tangentGradientY += queryGradient.coordinateY * contributionWeight;
        sampleInOut.tangentGradientZ += queryGradient.coordinateZ * contributionWeight;
    }
}

inline void accumulatePreparedCraterContribution(
    const ImpactCraterRecord& crater, const PreparedObliqueCraterGeometry& geometry,
    const core::Vector3Double& queryDirection, double planetRadiusMeters, ImpactCraterSample& sampleInOut,
    double& weightedEjectaDepthNumeratorInOut,
    double surfaceGravityMetersPerSecondSquared = earthReferenceSurfaceGravityMetersPerSecondSquared,
    InteriorCraterFloodConstraint* interiorFloodConstraintOut = nullptr, bool computeTangentSlopes = true,
    bool elevationOnly = false) noexcept {
    if (interiorFloodConstraintOut != nullptr) {
        *interiorFloodConstraintOut = InteriorCraterFloodConstraint{};
    }
    double radialDistanceMeters = 0.0;
    const CraterProfileEvaluation profile = evaluatePreparedObliqueCraterAtDirection(
        crater, geometry, queryDirection, planetRadiusMeters, &radialDistanceMeters,
        surfaceGravityMetersPerSecondSquared, true, 1.0, computeTangentSlopes, elevationOnly);
    if (profile.elevationDeltaMeters == 0.0 &&
        (!computeTangentSlopes ||
         (profile.downrangeSlopeMetersPerMeter == 0.0 && profile.crossrangeSlopeMetersPerMeter == 0.0)) &&
        profile.brecciaDamageBoost == 0.0 && profile.wallTalusFraction == 0.0 && profile.ejectaThicknessMeters == 0.0 &&
        profile.ejectaRayIntensity == 0.0 && profile.boulderCoverage == 0.0 &&
        !(profile.interiorFlood.interiorFloodWeight > 0.0)) {
        return;
    }
    if (interiorFloodConstraintOut != nullptr) {
        *interiorFloodConstraintOut = profile.interiorFlood;
    }
    mergeCraterProfileIntoSample(crater, geometry, queryDirection, profile, 1.0, sampleInOut,
                                 weightedEjectaDepthNumeratorInOut);
}

inline void accumulateSingleCraterContribution(
    const ImpactCraterRecord& crater, const core::Vector3Double& queryDirection, double planetRadiusMeters,
    ImpactCraterSample& sampleInOut, double& weightedEjectaDepthNumeratorInOut,
    double surfaceGravityMetersPerSecondSquared = earthReferenceSurfaceGravityMetersPerSecondSquared,
    InteriorCraterFloodConstraint* interiorFloodConstraintOut = nullptr, bool computeTangentSlopes = true,
    bool elevationOnly = false) noexcept {
    if (interiorFloodConstraintOut != nullptr) {
        *interiorFloodConstraintOut = InteriorCraterFloodConstraint{};
    }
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

    const PreparedObliqueCraterGeometry geometry =
        prepareObliqueCraterGeometry(crater, surfaceGravityMetersPerSecondSquared);
    accumulatePreparedCraterContribution(crater, geometry, queryDirection, planetRadiusMeters, sampleInOut,
                                         weightedEjectaDepthNumeratorInOut, surfaceGravityMetersPerSecondSquared,
                                         interiorFloodConstraintOut, computeTangentSlopes, elevationOnly);
}

[[nodiscard]] inline ImpactCraterRecord synthesizeMesoscaleCraterRecord(
    const core::Vector3Double& centerDirection, double diameterMeters, double gravityMetersPerSecondSquared,
    double burialFillMeters, double degradationFraction, std::uint32_t ownerCellIndex,
    double impactAngleRadians = obliqueEjectaThresholdRadians, double impactAzimuthRadians = 0.0,
    std::uint64_t morphologySeed = 0U) noexcept {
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
        .morphologySeed = morphologySeed,
    };
}

} // namespace derivean::simulation::crustalImpacts
