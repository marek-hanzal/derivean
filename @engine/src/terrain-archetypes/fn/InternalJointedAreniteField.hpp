#pragma once

#include "multiscale-field/fn/BuildPlanetaryTruthSample.hpp"
#include "multiscale-field/fn/EvaluateMultiscaleFieldContext.hpp"
#include "multiscale-field/schema/MultiscaleFieldContext.hpp"
#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalJointedAreniteProfile.hpp"
#include "terrain-archetypes/fn/InternalOrogenicPlanetaryBasis.hpp"
#include "terrain-archetypes/fn/InternalPlanetaryLandformOperators.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::engine::terrainArchetypes::detail {

struct JointedArenitePointSample {
    double reliefMeters = jointedAreniteChasmFloorBaselineMeters;
    double chasmFloorElevationOffsetMeters = jointedAreniteChasmFloorBaselineMeters;
    double heightAboveChasmFloorMeters = 0.0;
    double massifClusterMask = 0.0;
    double pillarWallMask = 0.0;
    double pillarSummitMask = 0.0;
    double talusApronMask = 0.0;
    double fluteStreakPhase = 0.5;
    double towerToneSeed = 0.5;
};

struct JointedAreniteMacroSample {
    double reliefMeters = jointedAreniteChasmFloorBaselineMeters;
    double chasmFloorElevationOffsetMeters = jointedAreniteChasmFloorBaselineMeters;
    double heightAboveChasmFloorMeters = 0.0;
    double macroSlopeGradient = 0.0;
    double macroUpwardNormalCosine = 1.0;
    double massifClusterMask = 0.0;
    double pillarWallMask = 0.0;
    double pillarSummitMask = 0.0;
    double talusApronMask = 0.0;
    double fluteStreakPhase = 0.5;
    double towerToneSeed = 0.5;
};

// Evaluates dissected polygonal-jointed quartz-arenite pillar massifs separated by meandering glades & winding chasms
// across Band A (0.25..16 m voxels, 100% LOD-invariant monolith height -> ZERO floating LOD roofs or Band A/B seam!),
// Band B (continuous smooth fade across 17..44 m filter width into 280 m coalesced fortress clusters & winding glades),
// and Band C (1,040 m steep-rimmed sandstone tableland massifs). Anchors floors cleanly >= +6 m above baseElevation.
[[nodiscard]] inline JointedArenitePointSample evaluateJointedArenitePoint(
    const core::Vector3Double& unitDirection, const WorldArchetypeContext& worldContext,
    double horizontalFilterWidthMeters, const std::array<core::Vector3Double, 3U>& basis,
    const std::array<OrogenicPlanetaryAxisFrame, 6U>& frames,
    const multiscaleField::MultiscaleFieldContext* multiscaleContext = nullptr) noexcept {
    const std::uint64_t seed = worldContext.planetSeed;
    const PlanetaryTriplanarFrame triplanarFrame = buildPlanetaryTriplanarFrame(unitDirection, worldContext, basis);
    const core::Vector3Double& sphereSurfaceMeters = triplanarFrame.sphereSurfaceMeters;
    const double safeFilterWidthMeters = sanitizeNonNegativeDouble(horizontalFilterWidthMeters);
    const double vigor = computeJointedAreniteVigor(worldContext);

    multiscaleField::MultiscaleFieldContext localMultiscaleContext{};
    if (multiscaleContext == nullptr) {
        multiscaleField::PlanetaryTruthSample truthSample =
            multiscaleField::buildPlanetaryTruthSampleFromWorldContext(worldContext);
        truthSample.surfaceUnitNormal = unitDirection;
        localMultiscaleContext =
            multiscaleField::evaluateMultiscaleFieldContext(truthSample, sphereSurfaceMeters, seed);
    }
    const multiscaleField::MultiscaleFieldContext& activeMultiscale =
        multiscaleContext != nullptr ? *multiscaleContext : localMultiscaleContext;
    const double mesoRidgeSpine = sanitizeClampedUnitDouble(activeMultiscale.meso.ridgeSpineFactor);
    const double plateauEscarpment = sanitizeClampedUnitDouble(activeMultiscale.meso.plateauEscarpmentWeight);
    const double mesoValleyFloor = sanitizeClampedUnitDouble(activeMultiscale.meso.valleyFloorWeight);
    const double escarpmentRim = sanitizeClampedUnitDouble(activeMultiscale.site.escarpmentRimWeight);
    const double outcropExposure = sanitizeClampedUnitDouble(activeMultiscale.site.outcropExposureWeight);
    const double escarpmentFocus =
        std::clamp(std::max(0.55 * plateauEscarpment + 0.25 * escarpmentRim + 0.20 * outcropExposure,
                            0.68 * mesoRidgeSpine + 0.32 * outcropExposure),
                   0.0, 1.0);
    const double escarpmentClusterBias = 0.08 * evaluateHermiteSmoothStep(0.24, 0.58, escarpmentFocus) -
                                         0.44 * evaluateHermiteSmoothStep(0.42, 0.78, mesoValleyFloor);

    // 1. Macro tableland clusters (~1,080 m) concentrated along eroded plateau escarpment margins & fracture rims
    //    while broad mesoscale valley floors open into sunlit clearings and serene meadows.
    const core::Vector3Double rotatedMacroPosition = rotatePositionIntoAxisFrame(sphereSurfaceMeters, frames[0U]);
    const core::Vector3Double rotatedMesoPosition = rotatePositionIntoAxisFrame(sphereSurfaceMeters, frames[3U]);
    const double macroTablelandWave =
        0.64 * evaluateSmoothLatticeNoiseSigned(rotatedMacroPosition, 1'040.0, seed ^ 0x4D415353494631ULL) +
        0.36 * evaluateSmoothLatticeNoiseSigned(rotatedMesoPosition, 440.0, seed ^ 0x4D415353494632ULL) +
        escarpmentClusterBias;
    const double macroTablelandMask = evaluateHermiteSmoothStep(-0.08, 0.14, macroTablelandWave);
    const double clearingLandmarkMask = evaluateHermiteSmoothStep(-0.62, -0.18, macroTablelandWave) *
                                        (1.0 - 0.55 * evaluateHermiteSmoothStep(0.45, 0.85, mesoValleyFloor));

    // 2. Mesoscale organic coalesced rock-city clusters (~280 m) parted by domain-warped meandering glade corridors.
    const double nyquistBastion = evaluateMacroSilhouetteNyquistWeight(380.0, safeFilterWidthMeters);

    double bastionMask = macroTablelandMask;
    double bastionVariation = 0.0;
    if (nyquistBastion > 1.0e-4 && macroTablelandMask > 1.0e-4) {
        const core::Vector3Double gladeWarpOffsetMeters{
            78.0 * evaluateSmoothLatticeNoiseSigned(rotatedMacroPosition, 420.0, seed ^ 0x474C4144455731ULL),
            78.0 * evaluateSmoothLatticeNoiseSigned(rotatedMesoPosition, 420.0, seed ^ 0x474C4144455732ULL),
            78.0 * evaluateSmoothLatticeNoiseSigned(rotatedMacroPosition, 380.0, seed ^ 0x474C4144455733ULL),
        };
        const core::Vector3Double warpedMesoPosition = core::addVectors(rotatedMesoPosition, gladeWarpOffsetMeters);
        const double meanderingGladeBand =
            std::abs(evaluateSmoothLatticeNoiseSigned(warpedMesoPosition, 380.0, seed ^ 0x4241535431ULL));
        const double amphitheaterPocket =
            evaluateSmoothLatticeNoiseSigned(warpedMesoPosition, 260.0, seed ^ 0x4241535432ULL);
        const double organicGladeCut = evaluateHermiteSmoothStep(0.05, 0.17, meanderingGladeBand) *
                                       evaluateHermiteSmoothStep(-0.62, -0.32, amphitheaterPocket);
        bastionVariation = evaluateSmoothLatticeNoiseSigned(warpedMesoPosition, 210.0, seed ^ 0x42415354494F31ULL);
        bastionMask = macroTablelandMask * std::lerp(1.0, organicGladeCut, nyquistBastion);
    }

    const double valleyUndulationMeters =
        2.8 * evaluateSmoothLatticeNoiseSigned(rotatedMacroPosition, 640.0, seed ^ 0x56414C4C455931ULL) +
        1.15 * evaluateWavelengthNyquistWeight(95.0, safeFilterWidthMeters) *
            evaluateSmoothLatticeNoiseSigned(rotatedMesoPosition, 95.0, seed ^ 0x56414C4C455932ULL);
    const double chasmFloorOffsetMeters =
        std::max(6.2, jointedAreniteChasmFloorBaselineMeters + 2.2 + valleyUndulationMeters);

    const double tablelandBastionHeightMeters =
        68.0 * vigor * bastionMask * std::clamp(0.88 + 0.18 * nyquistBastion * bastionVariation, 0.65, 1.14);

    // 3. Individual polygonal sandstone monoliths, winding chasms, and isolated clearing spires: silhouette-invariant
    //    across clipmap Rings 0..5 (0..6.1 km) so sandstone towers never grow out of flat ground during flight!
    const double nyquistSubPillars = evaluateMacroSilhouetteNyquistWeight(260.0, safeFilterWidthMeters);
    double detailedHeightMeters = tablelandBastionHeightMeters;
    double detailedWallMask =
        evaluateHermiteSmoothStep(0.10, 0.78, bastionMask) * (1.0 - evaluateHermiteSmoothStep(0.84, 0.98, bastionMask));
    double detailedSummitMask = evaluateHermiteSmoothStep(0.82, 0.97, bastionMask);
    double detailedTalusMask =
        evaluateHermiteSmoothStep(0.03, 0.16, bastionMask) * (1.0 - evaluateHermiteSmoothStep(0.18, 0.42, bastionMask));
    double detailedFlutePhase = 0.5;
    double detailedToneSeed = 0.5 + 0.35 * bastionVariation;

    if (nyquistSubPillars > 1.0e-4 && (bastionMask > 1.0e-4 || clearingLandmarkMask > 1.0e-4)) {
        double gateSum = 0.0;
        double blendedPillarHeight = 0.0, blendedWallMask = 0.0, blendedSummitMask = 0.0;
        double blendedTalusMask = 0.0, blendedFlutePhase = 0.0, blendedToneSeed = 0.0;
        const double effectiveMassifMask =
            std::clamp(bastionMask * (0.92 + 0.16 * nyquistBastion * bastionVariation), 0.0, 1.12);
        const double effectiveClearingMask = std::clamp(clearingLandmarkMask, 0.0, 1.0);
        for (std::size_t faceIndex = 0U; faceIndex < 3U; ++faceIndex) {
            const double gate = triplanarFrame.faceGates[faceIndex];
            if (!(gate > 1.0e-4)) {
                continue;
            }
            const JointedAreniteFaceSample faceSample = evaluateJointedAreniteFace(
                triplanarFrame.faceCoordinates[faceIndex][0U], triplanarFrame.faceCoordinates[faceIndex][1U],
                sphereSurfaceMeters, effectiveMassifMask, effectiveClearingMask, safeFilterWidthMeters,
                seed ^ (static_cast<std::uint64_t>(faceIndex + 1U) * 0x517CC1B727220A95ULL));
            gateSum += gate;
            blendedPillarHeight += gate * faceSample.pillarHeightMeters;
            blendedWallMask += gate * faceSample.pillarWallMask;
            blendedSummitMask += gate * faceSample.pillarSummitMask;
            blendedTalusMask += gate * faceSample.talusApronMask;
            blendedFlutePhase += gate * faceSample.fluteStreakPhase;
            blendedToneSeed += gate * faceSample.towerToneSeed;
        }
        if (gateSum > 1.0e-6) {
            const double inverseGateSum = 1.0 / gateSum;
            detailedHeightMeters = blendedPillarHeight * inverseGateSum * vigor;
            detailedWallMask = blendedWallMask * inverseGateSum;
            detailedSummitMask = blendedSummitMask * inverseGateSum;
            detailedTalusMask = blendedTalusMask * inverseGateSum;
            detailedFlutePhase = blendedFlutePhase * inverseGateSum;
            detailedToneSeed = blendedToneSeed * inverseGateSum;
        }
    }

    const double heightAboveChasmFloorMeters =
        std::max(0.0, std::lerp(tablelandBastionHeightMeters, detailedHeightMeters, nyquistSubPillars));
    const double totalReliefMeters = std::max(6.0, chasmFloorOffsetMeters + heightAboveChasmFloorMeters);

    return JointedArenitePointSample{
        .reliefMeters = totalReliefMeters,
        .chasmFloorElevationOffsetMeters = chasmFloorOffsetMeters,
        .heightAboveChasmFloorMeters = heightAboveChasmFloorMeters,
        .massifClusterMask = bastionMask,
        .pillarWallMask = std::clamp(std::lerp(evaluateHermiteSmoothStep(0.10, 0.78, bastionMask) *
                                                   (1.0 - evaluateHermiteSmoothStep(0.84, 0.98, bastionMask)),
                                               detailedWallMask, nyquistSubPillars),
                                     0.0, 1.0),
        .pillarSummitMask = std::clamp(
            std::lerp(evaluateHermiteSmoothStep(0.82, 0.97, bastionMask), detailedSummitMask, nyquistSubPillars), 0.0,
            1.0),
        .talusApronMask = std::clamp(std::lerp(evaluateHermiteSmoothStep(0.03, 0.16, bastionMask) *
                                                   (1.0 - evaluateHermiteSmoothStep(0.18, 0.42, bastionMask)),
                                               detailedTalusMask, nyquistSubPillars),
                                     0.0, 1.0),
        .fluteStreakPhase = std::clamp(detailedFlutePhase, 0.0, 1.0),
        .towerToneSeed = std::clamp(detailedToneSeed, 0.0, 1.0),
    };
}

[[nodiscard]] inline JointedAreniteMacroSample evaluateJointedAreniteMacroSample(
    const core::Vector3Double& queryPositionMeters, const WorldArchetypeContext& worldContext,
    double horizontalFilterWidthMeters,
    const multiscaleField::MultiscaleFieldContext* multiscaleContext = nullptr) noexcept {
    const core::Vector3Double unitDirection = resolveQuerySurfaceUnitDirection(queryPositionMeters, worldContext);
    const double planetRadiusMeters = resolveSafePlanetRadiusMeters(worldContext);
    const auto basis = buildGlobalSeededRotationBasis(worldContext.planetSeed ^ 0x4152454E49544531ULL);
    const auto frames = buildGlobalIcosahedralAxisFrames(worldContext.planetSeed ^ 0x4152454E49544532ULL);
    const JointedArenitePointSample center = evaluateJointedArenitePoint(
        unitDirection, worldContext, horizontalFilterWidthMeters, basis, frames, multiscaleContext);
    const double probeStepMeters = std::clamp(0.40 * horizontalFilterWidthMeters, 0.85, 18.0);
    const MacroLandformSlopeSample slopeSample = evaluatePlanetaryMacroSlopeFromRelief(
        unitDirection, planetRadiusMeters, center.reliefMeters, probeStepMeters,
        [&](const core::Vector3Double& probeDirection) noexcept {
            return evaluateJointedArenitePoint(probeDirection, worldContext, horizontalFilterWidthMeters, basis, frames)
                .reliefMeters;
        });

    return JointedAreniteMacroSample{
        .reliefMeters = center.reliefMeters,
        .chasmFloorElevationOffsetMeters = center.chasmFloorElevationOffsetMeters,
        .heightAboveChasmFloorMeters = center.heightAboveChasmFloorMeters,
        .macroSlopeGradient = slopeSample.macroSlopeGradient,
        .macroUpwardNormalCosine = slopeSample.macroUpwardNormalCosine,
        .massifClusterMask = center.massifClusterMask,
        .pillarWallMask = center.pillarWallMask,
        .pillarSummitMask = center.pillarSummitMask,
        .talusApronMask = center.talusApronMask,
        .fluteStreakPhase = center.fluteStreakPhase,
        .towerToneSeed = center.towerToneSeed,
    };
}

} // namespace derivean::engine::terrainArchetypes::detail
