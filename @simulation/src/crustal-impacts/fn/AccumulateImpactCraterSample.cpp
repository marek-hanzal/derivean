#include "crustal-impacts/fn/AccumulateImpactCraterSample.hpp"

#include "crustal-impacts/fn/EvaluateCraterAftermathMorphology.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::crustalImpacts {

CraterProfileEvaluation evaluatePreparedObliqueCraterAtDirection(
    const ImpactCraterRecord& crater, const PreparedObliqueCraterGeometry& geometry,
    const core::Vector3Double& queryDirection, double planetRadiusMeters, double* radialDistanceMetersOut,
    double surfaceGravityMetersPerSecondSquared, bool includeAftermathMorphology, double positiveEjectaVolumeScale,
    bool computeTangentSlopes, bool elevationOnly) noexcept {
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

void mergeCraterProfileIntoSample(const ImpactCraterRecord& crater, const PreparedObliqueCraterGeometry& geometry,
                                  const core::Vector3Double& queryDirection, const CraterProfileEvaluation& profile,
                                  double contributionWeight, ImpactCraterSample& sampleInOut,
                                  double& weightedEjectaDepthNumeratorInOut, double maximumChannelWeight) noexcept {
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

void accumulatePreparedCraterContribution(const ImpactCraterRecord& crater,
                                          const PreparedObliqueCraterGeometry& geometry,
                                          const core::Vector3Double& queryDirection, double planetRadiusMeters,
                                          ImpactCraterSample& sampleInOut, double& weightedEjectaDepthNumeratorInOut,
                                          double surfaceGravityMetersPerSecondSquared,
                                          InteriorCraterFloodConstraint* interiorFloodConstraintOut,
                                          bool computeTangentSlopes, bool elevationOnly,
                                          double contributionWeight) noexcept {
    if (interiorFloodConstraintOut != nullptr) {
        *interiorFloodConstraintOut = InteriorCraterFloodConstraint{};
    }
    if (!(contributionWeight > 0.0)) {
        return;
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
    mergeCraterProfileIntoSample(crater, geometry, queryDirection, profile, contributionWeight, sampleInOut,
                                 weightedEjectaDepthNumeratorInOut);
}

void accumulateSingleCraterContribution(const ImpactCraterRecord& crater, const core::Vector3Double& queryDirection,
                                        double planetRadiusMeters, ImpactCraterSample& sampleInOut,
                                        double& weightedEjectaDepthNumeratorInOut,
                                        double surfaceGravityMetersPerSecondSquared,
                                        InteriorCraterFloodConstraint* interiorFloodConstraintOut,
                                        bool computeTangentSlopes, bool elevationOnly) noexcept {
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

} // namespace derivean::simulation::crustalImpacts
