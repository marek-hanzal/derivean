#pragma once

#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalGlacialCryosphereProfile.hpp"
#include "terrain-archetypes/fn/InternalOrogenicPlanetaryBasis.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"
#include "vector/fn/SphericalGeometry.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::engine::terrainArchetypes::detail {

struct GlacialCryospherePointSample {
    double reliefMeters = 0.0;
    double combinedWallCoordinate = 1.5;
    double medialMoraineWeight = 0.0;
    double lateralMoraineWeight = 0.0;
    double crevasseDepthFraction = 0.0;
    double crevasseRimWeight = 0.0;
    double ogiveBlueIceFraction = 0.0;
    double nunatakExposure = 0.0;
    double wallRockTrimlineMask = 0.0;
    double couloirSnowMask = 0.0;
    double tongueIceMask = 0.0;
};

struct GlacialCryosphereMacroSample {
    double reliefMeters = 0.0, macroSlopeGradient = 0.0, macroUpwardNormalCosine = 1.0, combinedWallCoordinate = 1.5;
    double medialMoraineWeight = 0.0, lateralMoraineWeight = 0.0, crevasseDepthFraction = 0.0, crevasseRimWeight = 0.0;
    double ogiveBlueIceFraction = 0.0, nunatakExposure = 0.0, wallRockTrimlineMask = 0.0, couloirSnowMask = 0.0;
    double tongueIceMask = 0.0;
};

// Evaluates continuous Patagonia / Vatnajokull glacial icefields, sweeping U-shaped outlet troughs (pow(|u|, 3.6)),
// broad convex white neve domes pierced selectively by Fitz Roy-style dark nunatak spires, continuous sinuous dark
// lateral & medial moraine ribbons, and glowing sapphire-turquoise arcuate crevasse fields.
// Anchors lowest glacier/crevasse floor safely >= 0 m above baseElevation so horizon clipmaps never cast false roofs.
[[nodiscard]] inline GlacialCryospherePointSample evaluateGlacialCryospherePoint(
    const core::Vector3Double& unitDirection, const WorldArchetypeContext& worldContext,
    double horizontalFilterWidthMeters, const std::array<core::Vector3Double, 3U>& basis,
    const std::array<OrogenicPlanetaryAxisFrame, 6U>& frames) noexcept {
    const double planetRadiusMeters =
        (std::isfinite(worldContext.planetRadiusMeters) && worldContext.planetRadiusMeters > 0.0)
            ? worldContext.planetRadiusMeters
            : defaultPlanetRadiusMeters;
    const std::uint64_t seed = worldContext.planetSeed;
    const core::Vector3Double sphereSurfaceMeters = core::scaleVector(unitDirection, planetRadiusMeters);

    const double coordinateZero = core::computeDotProduct(sphereSurfaceMeters, basis[0U]);
    const double coordinateOne = core::computeDotProduct(sphereSurfaceMeters, basis[1U]);
    const double coordinateTwo = core::computeDotProduct(sphereSurfaceMeters, basis[2U]);
    const double absoluteZero = std::abs(core::computeDotProduct(unitDirection, basis[0U]));
    const double absoluteOne = std::abs(core::computeDotProduct(unitDirection, basis[1U]));
    const double absoluteTwo = std::abs(core::computeDotProduct(unitDirection, basis[2U]));
    const double dominantProjection = std::max({absoluteZero, absoluteOne, absoluteTwo});
    const std::array<double, 3U> faceGates{{
        evaluateHermiteSmoothStep(dominantProjection - 0.14, dominantProjection - 0.02, absoluteZero),
        evaluateHermiteSmoothStep(dominantProjection - 0.14, dominantProjection - 0.02, absoluteOne),
        evaluateHermiteSmoothStep(dominantProjection - 0.14, dominantProjection - 0.02, absoluteTwo),
    }};
    const std::array<std::array<double, 2U>, 3U> faceCoordinates{
        {{coordinateOne, coordinateTwo}, {coordinateTwo, coordinateZero}, {coordinateZero, coordinateOne}}};

    double combinedWall = 2.0;
    double bestFaceWeightSum = 0.0;
    double blendedMedialWeight = 0.0, blendedMedialHeight = 0.0, blendedLateralWeight = 0.0, blendedLateralHeight = 0.0;
    double blendedCrevasseDepth = 0.0, blendedCrevasseRim = 0.0, blendedOgiveBlue = 0.0, blendedOgiveWave = 0.0;
    double blendedConfluence = 0.0;
    for (std::size_t faceIndex = 0U; faceIndex < 3U; ++faceIndex) {
        const double gate = faceGates[faceIndex];
        if (!(gate > 1.0e-4)) {
            continue;
        }
        const GlacialTroughFaceSample faceSample = evaluateGlacialTroughFace(
            faceCoordinates[faceIndex][0U], faceCoordinates[faceIndex][1U], sphereSurfaceMeters,
            horizontalFilterWidthMeters, seed ^ (static_cast<std::uint64_t>(faceIndex + 1U) * 0x517CC1B727220A95ULL));
        combinedWall =
            evaluatePolynomialSmoothMinimum(combinedWall, faceSample.combinedWallCoordinate + 2.2 * (1.0 - gate), 0.14);
        const double faceBlendWeight =
            gate * (1.0 - evaluateHermiteSmoothStep(0.95, 1.45, faceSample.combinedWallCoordinate)) + 1.0e-4 * gate;
        bestFaceWeightSum += faceBlendWeight;
        blendedMedialWeight = std::max(blendedMedialWeight, faceSample.medialMoraineWeight * gate);
        blendedMedialHeight = std::max(blendedMedialHeight, faceSample.medialMoraineHeightMeters * gate);
        blendedLateralWeight = std::max(blendedLateralWeight, faceSample.lateralMoraineWeight * gate);
        blendedLateralHeight = std::max(blendedLateralHeight, faceSample.lateralMoraineHeightMeters * gate);
        blendedCrevasseDepth =
            evaluatePolynomialSmoothMaximum(blendedCrevasseDepth, faceSample.crevasseDepthMeters * gate, 0.8);
        blendedCrevasseRim = std::max(blendedCrevasseRim, faceSample.crevasseRimWeight * gate);
        blendedOgiveBlue = std::max(blendedOgiveBlue, faceSample.ogiveBlueIceFraction * gate);
        blendedOgiveWave += faceSample.ogiveWaveMeters * faceBlendWeight;
        blendedConfluence = std::max(blendedConfluence, faceSample.confluenceWeight * gate);
    }
    if (bestFaceWeightSum > 1.0e-6) {
        blendedOgiveWave /= bestFaceWeightSum;
    }

    const double vigor = computeGlacialCryosphereVigor(worldContext);
    const double tongueMask = 1.0 - evaluateHermiteSmoothStep(0.70, 0.82, combinedWall);

    // 1. Anchored convex parabolic glacier ice tongue (+34 m floor, +38 m crown, +-3.2 m ogives) minus smooth
    // crevasses.
    const double crownFraction = std::clamp(combinedWall / 0.82, 0.0, 1.0);
    const double glacierCrownMeters = 38.0 * (1.0 - crownFraction * crownFraction) * tongueMask;
    const double iceTongueElevationMeters =
        34.0 + glacierCrownMeters + blendedOgiveWave * tongueMask - blendedCrevasseDepth * tongueMask;

    // 2. Steep glacially-scoured U-shaped trough walls (pow(u, 3.6) cross-section) rising smoothly onto broad neve
    // domes.
    const double rawWallFraction = std::max(0.0, (combinedWall - 0.16) / 1.12);
    const double smoothWallFraction =
        std::clamp(1.0 - evaluatePolynomialSmoothMaximum(0.0, 1.0 - rawWallFraction, 0.16), 0.0, 1.0);
    const double nyquistWallButtress = evaluateWavelengthNyquistWeight(260.0, horizontalFilterWidthMeters);
    const double wallFluteMask = evaluateHermiteSmoothStep(0.84, 0.98, combinedWall) *
                                 (1.0 - evaluateHermiteSmoothStep(1.18, 1.38, combinedWall));
    double wallScourMeters = 0.0;
    if (wallFluteMask > 1.0e-4 && nyquistWallButtress > 1.0e-4) {
        const double spurRidge =
            evaluateSharpRidgedOctave(sphereSurfaceMeters, frames[3U], 300.0, 1.60, seed ^ 0x5557414C31ULL) - 0.35;
        wallScourMeters = 24.0 * wallFluteMask * nyquistWallButtress * spurRidge;
    }
    const double troughWallRiseMeters = (325.0 * std::pow(smoothWallFraction, 3.6) + wallScourMeters) * vigor;

    // 3. Vast rolling white Vatnajokull neve icefield domes across interfluves (+115 m broad snow swells).
    const double nevePlateauMask = evaluateHermiteSmoothStep(1.02, 1.54, combinedWall);
    const double nyquistSastrugi = evaluateWavelengthNyquistWeight(140.0, horizontalFilterWidthMeters);
    const double neveDomeMeters =
        nevePlateauMask *
        (110.0 + 48.0 * evaluateSmoothLatticeNoiseSigned(sphereSurfaceMeters, 5'200.0, seed ^ 0x4E45564531ULL) +
         20.0 * evaluateSmoothLatticeNoiseSigned(sphereSurfaceMeters, 2'100.0, seed ^ 0x4E45564533ULL) +
         2.6 * nyquistSastrugi * evaluateSmoothLatticeNoiseSigned(sphereSurfaceMeters, 140.0, seed ^ 0x4E45564532ULL)) *
        vigor;

    // 4. Selective dramatic Fitz Roy / Cerro Torre nunatak horn cathedrals piercing the broad white neve icefield
    //    (broad icefield province mask keeps 65% sweeping pristine white snowfields while focal massifs soar +550..920
    //    m!).
    const double clampedNunatakGate =
        std::clamp(evaluateHermiteSmoothStep(0.85, 1.12, combinedWall) +
                       0.50 * blendedConfluence * evaluateHermiteSmoothStep(0.72, 0.94, combinedWall),
                   0.0, 1.0);
    double nunatakHeightMeters = 0.0, nunatakExposure = 0.0, couloirSnowMask = 0.0;
    if (clampedNunatakGate > 1.0e-4) {
        const double provinceGate = evaluateHermiteSmoothStep(
            -0.12, 0.44, evaluateSmoothLatticeNoiseSigned(sphereSurfaceMeters, 4'800.0, seed ^ 0x50524F5631ULL));
        const double massifEnvelope =
            evaluateSharpRidgedOctave(sphereSurfaceMeters, frames[0U], 2'350.0, 1.65, seed ^ 0x4E554E4131ULL);
        const double hornSpireCore =
            evaluateSharpRidgedOctave(sphereSurfaceMeters, frames[2U], 1'050.0, 1.90, seed ^ 0x4E554E4132ULL);
        const double nyquistMediumFacet = evaluateWavelengthNyquistWeight(340.0, horizontalFilterWidthMeters);
        const double nyquistFineFacet = evaluateWavelengthNyquistWeight(145.0, horizontalFilterWidthMeters);
        const double mediumFacet =
            nyquistMediumFacet > 1.0e-4
                ? evaluateSharpRidgedOctave(sphereSurfaceMeters, frames[4U], 340.0, 1.75, seed ^ 0x4E554E4133ULL)
                : 0.42;
        const double fineFacet =
            nyquistFineFacet > 1.0e-4
                ? evaluateSharpRidgedOctave(sphereSurfaceMeters, frames[1U], 145.0, 1.85, seed ^ 0x4E554E4134ULL)
                : 0.42;
        const double massifFootprint = evaluateHermiteSmoothStep(
            0.36, 0.84, (0.50 * massifEnvelope + 0.50 * hornSpireCore) * (0.28 + 0.72 * provinceGate));
        const double sculptedSpire =
            0.48 * hornSpireCore + 0.32 * nyquistMediumFacet * mediumFacet + 0.20 * nyquistFineFacet * fineFacet;
        const double smoothBaseApron = std::pow(massifFootprint, 1.45);
        nunatakHeightMeters =
            520.0 * vigor * clampedNunatakGate * smoothBaseApron * (0.34 + 1.15 * std::pow(sculptedSpire, 1.38));
        nunatakExposure =
            std::clamp(clampedNunatakGate * evaluateHermiteSmoothStep(0.16, 0.52, smoothBaseApron), 0.0, 1.0);
        couloirSnowMask =
            std::clamp((1.0 - evaluateHermiteSmoothStep(0.18, 0.46, mediumFacet)) * nunatakExposure, 0.0, 1.0);
    }

    const double moraineElevationMeters = std::max(blendedMedialHeight, blendedLateralHeight);
    const double totalReliefMeters = std::max(0.0, iceTongueElevationMeters + troughWallRiseMeters + neveDomeMeters +
                                                       nunatakHeightMeters + moraineElevationMeters);

    return GlacialCryospherePointSample{
        .reliefMeters = totalReliefMeters,
        .combinedWallCoordinate = std::clamp(combinedWall, 0.0, 2.0),
        .medialMoraineWeight = blendedMedialWeight,
        .lateralMoraineWeight = blendedLateralWeight,
        .crevasseDepthFraction = std::clamp((blendedCrevasseDepth * tongueMask) / 5.4, 0.0, 1.0),
        .crevasseRimWeight = std::clamp(blendedCrevasseRim * tongueMask, 0.0, 1.0),
        .ogiveBlueIceFraction = std::clamp(blendedOgiveBlue * tongueMask, 0.0, 1.0),
        .nunatakExposure = nunatakExposure,
        .wallRockTrimlineMask = wallFluteMask,
        .couloirSnowMask = couloirSnowMask,
        .tongueIceMask = tongueMask,
    };
}

[[nodiscard]] inline GlacialCryosphereMacroSample evaluateGlacialCryosphereMacroSample(
    const core::Vector3Double& queryPositionMeters, const WorldArchetypeContext& worldContext,
    double horizontalFilterWidthMeters) noexcept {
    const core::Vector3Double unitDirection = sanitizeUnitDirectionVector(
        core::finitePosition(queryPositionMeters) && core::computeVectorLength(queryPositionMeters) > 1.0
            ? queryPositionMeters
            : worldContext.unitDirection);
    const double planetRadiusMeters =
        (std::isfinite(worldContext.planetRadiusMeters) && worldContext.planetRadiusMeters > 0.0)
            ? worldContext.planetRadiusMeters
            : defaultPlanetRadiusMeters;
    const auto basis = buildGlobalSeededRotationBasis(worldContext.planetSeed ^ 0x474C414349414C31ULL);
    const auto frames = buildGlobalIcosahedralAxisFrames(worldContext.planetSeed ^ 0x474C414349414C32ULL);
    const GlacialCryospherePointSample center =
        evaluateGlacialCryospherePoint(unitDirection, worldContext, horizontalFilterWidthMeters, basis, frames);

    core::Vector3Double eastTangent{};
    core::Vector3Double northTangent{};
    core::computeLocalEastNorthTangents(unitDirection, eastTangent, northTangent);
    const double probeStepMeters = std::clamp(0.45 * horizontalFilterWidthMeters, 1.5, 24.0);
    const double angularStepRadians = probeStepMeters / planetRadiusMeters;
    const core::Vector3Double eastDirection = sanitizeUnitDirectionVector(
        core::addVectors(unitDirection, core::scaleVector(eastTangent, angularStepRadians)));
    const core::Vector3Double northDirection = sanitizeUnitDirectionVector(
        core::addVectors(unitDirection, core::scaleVector(northTangent, angularStepRadians)));
    const double eastReliefMeters =
        evaluateGlacialCryospherePoint(eastDirection, worldContext, horizontalFilterWidthMeters, basis, frames)
            .reliefMeters;
    const double northReliefMeters =
        evaluateGlacialCryospherePoint(northDirection, worldContext, horizontalFilterWidthMeters, basis, frames)
            .reliefMeters;
    const double slopeGradient = std::hypot((eastReliefMeters - center.reliefMeters) / probeStepMeters,
                                            (northReliefMeters - center.reliefMeters) / probeStepMeters);

    return GlacialCryosphereMacroSample{
        .reliefMeters = center.reliefMeters,
        .macroSlopeGradient = slopeGradient,
        .macroUpwardNormalCosine = 1.0 / std::sqrt(1.0 + slopeGradient * slopeGradient),
        .combinedWallCoordinate = center.combinedWallCoordinate,
        .medialMoraineWeight = center.medialMoraineWeight,
        .lateralMoraineWeight = center.lateralMoraineWeight,
        .crevasseDepthFraction = center.crevasseDepthFraction,
        .crevasseRimWeight = center.crevasseRimWeight,
        .ogiveBlueIceFraction = center.ogiveBlueIceFraction,
        .nunatakExposure = center.nunatakExposure,
        .wallRockTrimlineMask = center.wallRockTrimlineMask,
        .couloirSnowMask = center.couloirSnowMask,
        .tongueIceMask = center.tongueIceMask,
    };
}

} // namespace derivean::engine::terrainArchetypes::detail
