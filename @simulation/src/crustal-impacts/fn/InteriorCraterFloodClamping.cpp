#include "crustal-impacts/fn/InteriorCraterFloodClamping.hpp"

#include "crustal-impacts/fn/AccumulateImpactCraterSample.hpp"
#include "crustal-impacts/fn/EvaluateFreshCraterShape.hpp"
#include "crustal-impacts/fn/EvaluateImpactGardenedRegolith.hpp"

#include <algorithm>
#include <array>
#include <cstdint>
#include <vector>

namespace derivean::simulation::crustalImpacts {

void appendActiveInteriorFloodConstraint(const InteriorCraterFloodConstraint& floodConstraint,
                                         std::array<InteriorCraterFloodConstraint, 8U>& inlineFloodConstraintsInOut,
                                         std::uint32_t& inlineFloodCountInOut,
                                         std::vector<InteriorCraterFloodConstraint>& overflowFloodConstraintsInOut,
                                         double& referenceFloodBurialMetersInOut) {
    if (!(floodConstraint.interiorFloodWeight > 0.0)) {
        return;
    }
    if (inlineFloodCountInOut < inlineFloodConstraintsInOut.size()) {
        inlineFloodConstraintsInOut[inlineFloodCountInOut++] = floodConstraint;
    } else {
        overflowFloodConstraintsInOut.push_back(floodConstraint);
    }
    referenceFloodBurialMetersInOut =
        std::max(referenceFloodBurialMetersInOut, floodConstraint.craterBurialDepthMeters);
}

void applySingleInteriorFloodConstraint(const InteriorCraterFloodConstraint& constraint,
                                        double preFloodElevationDeltaMeters, double& clampedElevationDeltaMetersInOut,
                                        double& exposureMaskInOut, double& slopeMultiplierInOut) noexcept {
    const double weight = std::clamp(constraint.interiorFloodWeight, 0.0, 1.0);
    if (!(weight > 0.0)) {
        return;
    }
    const double floodHead = constraint.floodHeadAboveUnburiedMeters;
    const double fillet = std::max(constraint.shorelineFilletMeters, 0.0);
    double floodedWithPreFlood = 0.0;
    double floodedSlopeMultiplier = 1.0;
    evaluateCompactSmoothMaximum(preFloodElevationDeltaMeters - floodHead, 1.0, 0.0, fillet, floodedWithPreFlood,
                                 floodedSlopeMultiplier);
    double floodedBaseline = 0.0;
    double unusedBaselineDerivative = 1.0;
    evaluateCompactSmoothMaximum(-floodHead, 1.0, 0.0, fillet, floodedBaseline, unusedBaselineDerivative);
    const double candidateDelta =
        (1.0 - weight) * preFloodElevationDeltaMeters + weight * (floodedWithPreFlood - floodedBaseline);
    if (preFloodElevationDeltaMeters >= 0.0) {
        clampedElevationDeltaMetersInOut = std::min(clampedElevationDeltaMetersInOut, candidateDelta);
    } else {
        clampedElevationDeltaMetersInOut = std::max(clampedElevationDeltaMetersInOut, candidateDelta);
    }
    const double candidateExposure =
        1.0 - weight * (1.0 - evaluateQuinticSmoothstep(0.0, std::max(fillet, 1.0e-6),
                                                        preFloodElevationDeltaMeters - floodHead));
    exposureMaskInOut = std::min(exposureMaskInOut, candidateExposure);
    slopeMultiplierInOut = std::min(slopeMultiplierInOut, (1.0 - weight) + weight * floodedSlopeMultiplier);
}

void applyActiveInteriorFloodConstraints(const std::array<InteriorCraterFloodConstraint, 8U>& inlineFloodConstraints,
                                         std::uint32_t inlineFloodCount,
                                         const std::vector<InteriorCraterFloodConstraint>& overflowFloodConstraints,
                                         double preFloodElevationDeltaMeters, double& clampedElevationDeltaMetersOut,
                                         double& exposureMaskOut, double& slopeMultiplierOut) noexcept {
    clampedElevationDeltaMetersOut = preFloodElevationDeltaMeters;
    exposureMaskOut = 1.0;
    slopeMultiplierOut = 1.0;
    for (std::uint32_t floodIndex = 0U; floodIndex < inlineFloodCount; ++floodIndex) {
        applySingleInteriorFloodConstraint(inlineFloodConstraints[floodIndex], preFloodElevationDeltaMeters,
                                           clampedElevationDeltaMetersOut, exposureMaskOut, slopeMultiplierOut);
    }
    for (const auto& constraint : overflowFloodConstraints) {
        applySingleInteriorFloodConstraint(constraint, preFloodElevationDeltaMeters, clampedElevationDeltaMetersOut,
                                           exposureMaskOut, slopeMultiplierOut);
    }
}

void mergeFloodedPreFloodAndPostFloodSamples(const ImpactCraterSample& preFloodMesoscaleSample,
                                             double preFloodWeightedEjectaDepthNumerator,
                                             const GardenedRegolithEvaluation& totalRegolith,
                                             const GardenedRegolithEvaluation& postFloodRegolith,
                                             double clampedPreFloodElevationDeltaMeters, double preFloodExposureMask,
                                             double preFloodSlopeMultiplier, ImpactCraterSample& sampleInOut,
                                             double& weightedEjectaDepthNumeratorInOut) noexcept {
    const auto blendMaximumChannel = [preFloodExposureMask](double postValue, double unfloodedValue) noexcept {
        const double clampedUnflooded = std::max(postValue, unfloodedValue);
        return postValue + preFloodExposureMask * (clampedUnflooded - postValue);
    };
    sampleInOut.elevationDeltaMeters += clampedPreFloodElevationDeltaMeters + postFloodRegolith.elevationDeltaMeters;
    sampleInOut.tangentGradientX += preFloodMesoscaleSample.tangentGradientX * preFloodSlopeMultiplier;
    sampleInOut.tangentGradientY += preFloodMesoscaleSample.tangentGradientY * preFloodSlopeMultiplier;
    sampleInOut.tangentGradientZ += preFloodMesoscaleSample.tangentGradientZ * preFloodSlopeMultiplier;
    sampleInOut.excavationDepthMeters =
        blendMaximumChannel(sampleInOut.excavationDepthMeters, preFloodMesoscaleSample.excavationDepthMeters);
    sampleInOut.exposedOpticalExcavationDepthMeters = blendMaximumChannel(
        sampleInOut.exposedOpticalExcavationDepthMeters, preFloodMesoscaleSample.exposedOpticalExcavationDepthMeters);
    sampleInOut.wallTalusFraction =
        blendMaximumChannel(sampleInOut.wallTalusFraction, preFloodMesoscaleSample.wallTalusFraction);
    sampleInOut.ejectaThicknessMeters += preFloodMesoscaleSample.ejectaThicknessMeters * preFloodExposureMask;
    weightedEjectaDepthNumeratorInOut += preFloodWeightedEjectaDepthNumerator * preFloodExposureMask;

    const double blendedRegolithBoulders =
        blendMaximumChannel(postFloodRegolith.boulderCoverage, totalRegolith.boulderCoverage);
    const double blendedRegolithRays =
        blendMaximumChannel(postFloodRegolith.ejectaRayIntensity, totalRegolith.ejectaRayIntensity);
    const double blendedRegolithBreccia =
        blendMaximumChannel(postFloodRegolith.brecciaDamageBoost, totalRegolith.brecciaDamageBoost);
    sampleInOut.boulderCoverage =
        std::max(blendMaximumChannel(sampleInOut.boulderCoverage, preFloodMesoscaleSample.boulderCoverage),
                 blendedRegolithBoulders);
    sampleInOut.ejectaRayIntensity =
        std::max(blendMaximumChannel(sampleInOut.ejectaRayIntensity, preFloodMesoscaleSample.ejectaRayIntensity),
                 blendedRegolithRays);
    sampleInOut.brecciaDamageBoost =
        std::max(blendMaximumChannel(sampleInOut.brecciaDamageBoost, preFloodMesoscaleSample.brecciaDamageBoost),
                 blendedRegolithBreccia);
    sampleInOut.regolithRoughnessVariation =
        std::clamp(postFloodRegolith.roughnessVariation +
                       preFloodExposureMask * (totalRegolith.roughnessVariation - postFloodRegolith.roughnessVariation),
                   -1.0, 1.0);
}

void accumulateUnfloodedGardenedRegolith(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                         const ImpactCraterCatalog& catalog,
                                         const ImpactCraterSpatialIndex& spatialIndex,
                                         const core::Vector3Double& unitDirection, std::uint32_t nearestCellIndex,
                                         const std::array<std::uint32_t, 3U>* preLocatedVertices,
                                         const std::array<double, 3U>* preLocatedWeights, bool elevationOnly,
                                         ImpactCraterSample& sampleInOut) noexcept {
    const GardenedRegolithEvaluation regolith =
        evaluateImpactGardenedRegolithAtDirection(surfaceGrid, catalog, spatialIndex, unitDirection, nearestCellIndex,
                                                  preLocatedVertices, preLocatedWeights, elevationOnly);
    sampleInOut.elevationDeltaMeters += regolith.elevationDeltaMeters;
    if (!elevationOnly) {
        sampleInOut.boulderCoverage = std::max(sampleInOut.boulderCoverage, regolith.boulderCoverage);
        sampleInOut.ejectaRayIntensity = std::max(sampleInOut.ejectaRayIntensity, regolith.ejectaRayIntensity);
        sampleInOut.brecciaDamageBoost = std::max(sampleInOut.brecciaDamageBoost, regolith.brecciaDamageBoost);
        sampleInOut.regolithRoughnessVariation = regolith.roughnessVariation;
    }
}

void accumulateSplitCohortPreparedCrater(
    const ImpactCraterRecord& crater, const PreparedObliqueCraterGeometry& geometry, double burialFillMeters,
    double floodSplitReferenceBurialMeters, const core::Vector3Double& unitDirection, double planetRadiusMeters,
    double gravityMetersPerSecondSquared, ImpactCraterSample& sampleInOut, double& weightedEjectaDepthNumeratorInOut,
    ImpactCraterSample* preFloodSampleOut, double* preFloodWeightedEjectaDepthNumeratorOut, bool computeTangentSlopes,
    bool elevationOnly, double contributionWeight) noexcept {
    if (!(contributionWeight > 0.0)) {
        return;
    }
    if (preFloodSampleOut != nullptr && preFloodWeightedEjectaDepthNumeratorOut != nullptr &&
        floodSplitReferenceBurialMeters > 0.0 && burialFillMeters > 0.0) {
        const double preFloodWeight =
            evaluateQuinticSmoothstep(0.05, 0.50, burialFillMeters / floodSplitReferenceBurialMeters);
        if (preFloodWeight >= 1.0) {
            accumulatePreparedCraterContribution(crater, geometry, unitDirection, planetRadiusMeters,
                                                 *preFloodSampleOut, *preFloodWeightedEjectaDepthNumeratorOut,
                                                 gravityMetersPerSecondSquared, nullptr, computeTangentSlopes,
                                                 elevationOnly, contributionWeight);
        } else if (preFloodWeight <= 0.0) {
            accumulatePreparedCraterContribution(crater, geometry, unitDirection, planetRadiusMeters, sampleInOut,
                                                 weightedEjectaDepthNumeratorInOut, gravityMetersPerSecondSquared,
                                                 nullptr, computeTangentSlopes, elevationOnly, contributionWeight);
        } else {
            double radialDistanceMeters = 0.0;
            const CraterProfileEvaluation profile = evaluatePreparedObliqueCraterAtDirection(
                crater, geometry, unitDirection, planetRadiusMeters, &radialDistanceMeters,
                gravityMetersPerSecondSquared, true, 1.0, computeTangentSlopes, elevationOnly);
            if (profile.elevationDeltaMeters != 0.0 ||
                (computeTangentSlopes &&
                 (profile.downrangeSlopeMetersPerMeter != 0.0 || profile.crossrangeSlopeMetersPerMeter != 0.0)) ||
                profile.brecciaDamageBoost != 0.0 || profile.wallTalusFraction != 0.0 ||
                profile.ejectaThicknessMeters != 0.0 || profile.ejectaRayIntensity != 0.0 ||
                profile.boulderCoverage != 0.0) {
                mergeCraterProfileIntoSample(crater, geometry, unitDirection, profile,
                                             preFloodWeight * contributionWeight, *preFloodSampleOut,
                                             *preFloodWeightedEjectaDepthNumeratorOut, contributionWeight);
                mergeCraterProfileIntoSample(crater, geometry, unitDirection, profile,
                                             (1.0 - preFloodWeight) * contributionWeight, sampleInOut,
                                             weightedEjectaDepthNumeratorInOut);
            }
        }
    } else {
        accumulatePreparedCraterContribution(crater, geometry, unitDirection, planetRadiusMeters, sampleInOut,
                                             weightedEjectaDepthNumeratorInOut, gravityMetersPerSecondSquared, nullptr,
                                             computeTangentSlopes, elevationOnly, contributionWeight);
    }
}

void finalizeFloodedCraterSample(const FloodedCraterFinalizationRequest& request, ImpactCraterSample& sampleInOut,
                                 double& weightedEjectaDepthNumeratorInOut) noexcept {
    GardenedRegolithEvaluation totalRegolith{};
    GardenedRegolithEvaluation postFloodRegolith{};
    if (request.includeGardenedRegolith) {
        evaluateChronologicalImpactGardenedRegolithAtDirection(
            request.surfaceGrid, request.catalog, request.spatialIndex, request.unitDirection, request.nearestCellIndex,
            request.referenceFloodBurialMeters, totalRegolith, postFloodRegolith, request.preLocatedVertices,
            request.preLocatedWeights, request.elevationOnly);
    }
    const double preFloodRegolithElevationDelta =
        totalRegolith.elevationDeltaMeters - postFloodRegolith.elevationDeltaMeters;
    const double preFloodElevationDelta =
        request.preFloodMesoscaleSample.elevationDeltaMeters + preFloodRegolithElevationDelta;
    double clampedPreFloodElevation = 0.0;
    double preFloodExposureMask = 1.0;
    double preFloodSlopeMultiplier = 1.0;
    applyActiveInteriorFloodConstraints(request.inlineFloodConstraints, request.inlineFloodCount,
                                        request.overflowFloodConstraints, preFloodElevationDelta,
                                        clampedPreFloodElevation, preFloodExposureMask, preFloodSlopeMultiplier);
    mergeFloodedPreFloodAndPostFloodSamples(request.preFloodMesoscaleSample,
                                            request.preFloodWeightedEjectaDepthNumerator, totalRegolith,
                                            postFloodRegolith, clampedPreFloodElevation, preFloodExposureMask,
                                            preFloodSlopeMultiplier, sampleInOut, weightedEjectaDepthNumeratorInOut);
}

} // namespace derivean::simulation::crustalImpacts
