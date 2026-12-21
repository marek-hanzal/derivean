#pragma once

#include "crustal-impacts/fn/EvaluateAftermathHarmonics.hpp"
#include "crustal-impacts/fn/ImpactCraterScaling.hpp"
#include "crustal-impacts/schema/PolarAftermathLayerContribution.hpp"
#include "crustal-impacts/schema/PolarAftermathLayerRequest.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <numbers>

namespace derivean::simulation::crustalImpacts {
namespace detail {

[[nodiscard]] inline PolarAftermathLayerContribution evaluatePolarAftermathLayer(
    const PolarAftermathLayerRequest& request) noexcept {
    PolarAftermathLayerContribution contribution{};
    if (!(request.reliefExposure > 0.0) || request.radialRingCount == 0U ||
        request.normalizedRadius < request.minimumNormalizedRadius ||
        request.normalizedRadius >= request.maximumNormalizedRadius || !(request.rimRadiusMeters > 0.0)) {
        return contribution;
    }

    const double radialSpan = request.maximumNormalizedRadius - request.minimumNormalizedRadius;
    const double radialRingWidth = radialSpan / static_cast<double>(request.radialRingCount);
    const double radialScaled = (request.normalizedRadius - request.minimumNormalizedRadius) / radialRingWidth;
    const std::uint32_t ringIndex =
        std::min(static_cast<std::uint32_t>(std::max(radialScaled, 0.0)), request.radialRingCount - 1U);
    const double localRadialFraction = radialScaled - static_cast<double>(ringIndex);
    const double ringMidpointRadius =
        request.minimumNormalizedRadius + (static_cast<double>(ringIndex) + 0.5) * radialRingWidth;
    const double radialProgress = (static_cast<double>(ringIndex) + 0.5) / static_cast<double>(request.radialRingCount);

    const std::uint32_t sectorCount = std::max<std::uint32_t>(
        8U, static_cast<std::uint32_t>(std::lround((2.0 * std::numbers::pi * ringMidpointRadius) / radialRingWidth)));
    constexpr double twoPi = 2.0 * std::numbers::pi;
    const double wrappedAzimuth =
        request.azimuthRadians < 0.0 ? (request.azimuthRadians + twoPi) : request.azimuthRadians;
    const double sectorWidthRadians = twoPi / static_cast<double>(sectorCount);
    const double sectorScaled = wrappedAzimuth / sectorWidthRadians;
    const std::uint32_t sectorIndex = static_cast<std::uint32_t>(std::max(sectorScaled, 0.0)) % sectorCount;
    const double localSectorFraction = sectorScaled - std::floor(sectorScaled);

    const std::uint64_t cellKey = request.craterSeed ^ request.layerSalt ^
                                  (static_cast<std::uint64_t>(ringIndex) * 0x9E3779B97F4A7C15ULL) ^
                                  (static_cast<std::uint64_t>(sectorIndex) * 0xBF58476D1CE4E5B9ULL);
    const std::uint64_t hashZero = advanceDeterministicImpactHash(cellKey);
    double occupancyThreshold =
        request.innerOccupancy + radialProgress * (request.outerOccupancy - request.innerOccupancy);
    if (request.isSecondaryPit) {
        // Evaluate ejecta-ray clustering strictly at the cell-constant sector midpoint azimuth so the occupancy gate
        // is invariant throughout polar cell (ringIndex, sectorIndex), preventing sheer vertical azimuth cliffs.
        const double sectorMidpointAzimuth = (static_cast<double>(sectorIndex) + 0.5) * sectorWidthRadians;
        const auto sectorHarmonics =
            buildAzimuthalHarmonicBasis(std::cos(sectorMidpointAzimuth), std::sin(sectorMidpointAzimuth));
        const double sectorRayHarmonic = evaluateEjectaRayHarmonicFromBasis(sectorHarmonics, request.raySeed);
        const double sectorPositiveRay = std::clamp((sectorRayHarmonic + 0.14) / 0.72, 0.0, 1.0);
        occupancyThreshold *= (0.40 + 0.60 * sectorPositiveRay);
    }
    if (hashToUnitOpenClosedDouble(hashZero) >= occupancyThreshold) {
        return contribution;
    }

    const std::uint64_t hashFirst = advanceDeterministicImpactHash(hashZero);
    const std::uint64_t hashSecond = advanceDeterministicImpactHash(hashFirst);
    const std::uint64_t hashThird = advanceDeterministicImpactHash(hashSecond);
    const double centerRadialFraction = 0.26 + 0.48 * hashToUnitOpenClosedDouble(hashFirst);
    const double centerSectorFraction = 0.26 + 0.48 * hashToUnitOpenClosedDouble(hashSecond);

    const double sectorArcWidthNormalized = ringMidpointRadius * sectorWidthRadians;
    const double deltaRadial = (localRadialFraction - centerRadialFraction) * radialRingWidth;
    const double deltaTangential = (localSectorFraction - centerSectorFraction) * sectorArcWidthNormalized;
    const double marginRadial = std::min(centerRadialFraction, 1.0 - centerRadialFraction) * radialRingWidth;
    const double marginTangential =
        std::min(centerSectorFraction, 1.0 - centerSectorFraction) * sectorArcWidthNormalized;

    if (request.isSecondaryPit) {
        // Melosh (1989) Ch. 6 outer secondary craters: D_sec <= 0.05 * D_primary; DeRivean shallow d/D = 0.12 choice.
        const double sizeDraw = 0.48 + 0.52 * hashToUnitOpenClosedDouble(hashThird);
        const double radialDecay = 1.0 - 0.30 * radialProgress;
        const double targetCoreRadius = 0.048 * sizeDraw * radialDecay;
        constexpr double pitCoreFraction = 0.50;
        const double supportRadial = std::min((targetCoreRadius * 1.24) / pitCoreFraction, 0.94 * marginRadial);
        const double supportTangential = std::min((targetCoreRadius * 0.80) / pitCoreFraction, 0.94 * marginTangential);
        if (!(supportRadial > 1.0e-6) || !(supportTangential > 1.0e-6)) {
            return contribution;
        }
        const double scaledRadial = deltaRadial / supportRadial;
        const double scaledTangential = deltaTangential / supportTangential;
        const double distanceSquared = scaledRadial * scaledRadial + scaledTangential * scaledTangential;
        if (!(distanceSquared < 1.0)) {
            return contribution;
        }
        const double kernel = -evaluateZeroNetVolumeRadialKernel(distanceSquared, pitCoreFraction);
        const double pitDiameterMeters =
            2.0 * pitCoreFraction * std::sqrt(supportRadial * supportTangential) * request.rimRadiusMeters;
        const double pitDepthMeters =
            std::min(0.12 * pitDiameterMeters, 0.45 * request.effectiveRimMeters) * request.reliefExposure;
        contribution.elevationDeltaMeters = pitDepthMeters * kernel;
        if (distanceSquared < pitCoreFraction * pitCoreFraction) {
            const double interiorWeight = 1.0 - distanceSquared / (pitCoreFraction * pitCoreFraction);
            contribution.brecciaBoost = std::clamp(0.55 * request.reliefExposure * interiorWeight, 0.0, 0.70);
        }
        return contribution;
    }

    // Bart & Melosh (2007, 2010) ejected angular cleaved boulders: B_max = 0.29 * D^(2/3), radially decaying, balanced.
    constexpr double boulderCoreFraction = 0.44;
    const double maximumSafeSupport = 0.94 * std::min(marginRadial, marginTangential);
    const double sizeDraw = 0.38 + 0.62 * std::pow(hashToUnitOpenClosedDouble(hashThird), 1.35);
    const double radialDecay = std::pow(1.0 / std::max(ringMidpointRadius, 1.0), 0.72);
    const double targetCoreRadius =
        (0.5 * request.maximumBoulderDiameterMeters * request.sizeScale * sizeDraw * radialDecay) /
        request.rimRadiusMeters;
    const double supportRadius = std::min(targetCoreRadius / boulderCoreFraction, maximumSafeSupport);
    if (!(supportRadius > 1.0e-6)) {
        return contribution;
    }
    double blockHeightFactor = 0.0;
    double rockInterior = 0.0;
    evaluateAngularCleavedBlockKernel(deltaRadial / supportRadius, deltaTangential / supportRadius, boulderCoreFraction,
                                      hashThird, blockHeightFactor, rockInterior);
    if (blockHeightFactor == 0.0 && rockInterior == 0.0) {
        return contribution;
    }

    const double actualBoulderDiameterMeters = 2.0 * boulderCoreFraction * supportRadius * request.rimRadiusMeters;
    // DeRivean continuum partially-embedded rock aspect ratio (0.36x exposed height-to-diameter; Bart & Melosh
    // 2007/2010 constrain horizontal diameter B_max rather than exposed height).
    const double boulderHeightMeters =
        std::min(0.36 * actualBoulderDiameterMeters, 0.72 * request.effectiveRimMeters) * request.reliefExposure;
    contribution.elevationDeltaMeters = boulderHeightMeters * blockHeightFactor;
    contribution.boulderCoverage = std::clamp(rockInterior * request.reliefExposure, 0.0, 1.0);
    return contribution;
}

} // namespace detail
} // namespace derivean::simulation::crustalImpacts
