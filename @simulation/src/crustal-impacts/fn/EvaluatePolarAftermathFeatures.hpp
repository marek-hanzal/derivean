// Polar crater aftermath layer evaluator (244 lines): evaluates Bart & Melosh (2007, 2010) strewn angular
// cleaved boulders and Melosh (1989) Ch. 6 cell-constant outer secondary pits using precomputed per-ring lookup tables.
#pragma once

#include "crustal-impacts/fn/EvaluateAftermathHarmonics.hpp"
#include "crustal-impacts/fn/ImpactCraterScaling.hpp"
#include "crustal-impacts/schema/PolarAftermathLayerContribution.hpp"
#include "crustal-impacts/schema/PolarAftermathLayerRequest.hpp"
#include "crustal-impacts/schema/PolarAftermathLayerTable.hpp"
#include "crustal-impacts/schema/PolarAftermathRingMetrics.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <numbers>

namespace derivean::simulation::crustalImpacts {
namespace detail {

template <std::size_t ringCount>
[[nodiscard]] inline PolarAftermathLayerTable<ringCount> buildPolarAftermathLayerTable(double minimumRadius,
                                                                                       double maximumRadius,
                                                                                       double innerOccupancy,
                                                                                       double outerOccupancy) noexcept {
    PolarAftermathLayerTable<ringCount> table{};
    const double radialSpan = maximumRadius - minimumRadius;
    table.radialRingWidth = radialSpan / static_cast<double>(ringCount);
    table.inverseRadialRingWidth = 1.0 / table.radialRingWidth;
    constexpr double twoPi = 2.0 * std::numbers::pi;
    for (std::size_t ringIndex = 0U; ringIndex < ringCount; ++ringIndex) {
        const double ringMidpointRadius =
            minimumRadius + (static_cast<double>(ringIndex) + 0.5) * table.radialRingWidth;
        const double radialProgress = (static_cast<double>(ringIndex) + 0.5) / static_cast<double>(ringCount);
        const std::uint32_t sectorCount = std::max<std::uint32_t>(
            8U, static_cast<std::uint32_t>(std::lround((twoPi * ringMidpointRadius) / table.radialRingWidth)));
        const double sectorWidthRadians = twoPi / static_cast<double>(sectorCount);
        table.rings[ringIndex] = PolarAftermathRingMetrics{
            .radialProgress = radialProgress,
            .sectorWidthRadians = sectorWidthRadians,
            .sectorArcWidthNormalized = ringMidpointRadius * sectorWidthRadians,
            .baseOccupancyThreshold = innerOccupancy + radialProgress * (outerOccupancy - innerOccupancy),
            .boulderRadialDecay = std::pow(1.0 / std::max(ringMidpointRadius, 1.0), 0.72),
            .sectorCount = sectorCount,
        };
    }
    return table;
}

[[nodiscard]] inline PolarAftermathLayerContribution evaluatePolarAftermathLayerWithMetrics(
    const PolarAftermathLayerRequest& request, std::uint32_t ringIndex, double radialRingWidth,
    double localRadialFraction, const PolarAftermathRingMetrics& metrics) noexcept {
    PolarAftermathLayerContribution contribution{};
    constexpr double twoPi = 2.0 * std::numbers::pi;
    constexpr double inverseTwoPi = 1.0 / twoPi;
    double normalizedAzimuthUnit = request.normalizedAzimuthUnit;
    if (normalizedAzimuthUnit < 0.0) {
        const double wrappedAzimuth =
            request.azimuthRadians < 0.0 ? (request.azimuthRadians + twoPi) : request.azimuthRadians;
        normalizedAzimuthUnit = wrappedAzimuth * inverseTwoPi;
    }

    const double sectorScaled = normalizedAzimuthUnit * static_cast<double>(metrics.sectorCount);
    std::uint32_t sectorIndex = static_cast<std::uint32_t>(std::max(sectorScaled, 0.0));
    const double localSectorFraction = sectorScaled - static_cast<double>(sectorIndex);
    if (sectorIndex >= metrics.sectorCount) {
        sectorIndex %= metrics.sectorCount;
    }

    const std::uint64_t cellKey = request.craterSeed ^ request.layerSalt ^
                                  (static_cast<std::uint64_t>(ringIndex) * 0x9E3779B97F4A7C15ULL) ^
                                  (static_cast<std::uint64_t>(sectorIndex) * 0xBF58476D1CE4E5B9ULL);
    const std::uint64_t hashZero = advanceDeterministicImpactHash(cellKey);
    const double occupancyDraw = hashToUnitOpenClosedDouble(hashZero);
    // For boulders occupancyThreshold == baseOccupancyThreshold; for secondary pits the ray modulation multiplier is
    // strictly <= 1.0, so occupancyDraw >= baseOccupancyThreshold always rejects immediately before trig/harmonics.
    if (occupancyDraw >= metrics.baseOccupancyThreshold) {
        return contribution;
    }

    const std::uint64_t hashFirst = advanceDeterministicImpactHash(hashZero);
    const std::uint64_t hashSecond = advanceDeterministicImpactHash(hashFirst);
    const double centerRadialFraction = 0.26 + 0.48 * hashToUnitOpenClosedDouble(hashFirst);
    const double centerSectorFraction = 0.26 + 0.48 * hashToUnitOpenClosedDouble(hashSecond);

    const double deltaRadial = (localRadialFraction - centerRadialFraction) * radialRingWidth;
    const double deltaTangential = (localSectorFraction - centerSectorFraction) * metrics.sectorArcWidthNormalized;
    const double marginRadial = std::min(centerRadialFraction, 1.0 - centerRadialFraction) * radialRingWidth;
    const double marginTangential =
        std::min(centerSectorFraction, 1.0 - centerSectorFraction) * metrics.sectorArcWidthNormalized;

    if (request.isSecondaryPit) {
        // Melosh (1989) Ch. 6 outer secondary craters: D_sec <= 0.05 * D_primary; DeRivean shallow d/D = 0.12 choice.
        // Reject points strictly outside the maximum possible cell support BEFORE evaluating sector harmonics/cos/sin.
        constexpr double pitCoreFraction = 0.50;
        constexpr double inversePitCoreFraction = 2.0;
        const double radialDecay = 1.0 - 0.30 * metrics.radialProgress;
        const double maximumTargetCoreRadius = 0.048 * radialDecay;
        const double upperSupportRadial =
            std::min(maximumTargetCoreRadius * (1.24 * inversePitCoreFraction), 0.94 * marginRadial);
        const double upperSupportTangential =
            std::min(maximumTargetCoreRadius * (0.80 * inversePitCoreFraction), 0.94 * marginTangential);
        if (!(upperSupportRadial > 1.0e-6) || !(upperSupportTangential > 1.0e-6)) {
            return contribution;
        }
        const double upperRadialFraction = deltaRadial / upperSupportRadial;
        const double upperTangentialFraction = deltaTangential / upperSupportTangential;
        if (!(upperRadialFraction * upperRadialFraction + upperTangentialFraction * upperTangentialFraction < 1.0)) {
            return contribution;
        }

        // Evaluate ejecta-ray clustering strictly at the cell-constant sector midpoint azimuth so the occupancy gate
        // is invariant throughout polar cell (ringIndex, sectorIndex), preventing sheer vertical azimuth cliffs.
        const double sectorMidpointAzimuth = (static_cast<double>(sectorIndex) + 0.5) * metrics.sectorWidthRadians;
        const auto sectorHarmonics =
            buildAzimuthalHarmonicBasis(std::cos(sectorMidpointAzimuth), std::sin(sectorMidpointAzimuth));
        const double sectorRayHarmonic = evaluateEjectaRayHarmonicFromBasis(sectorHarmonics, request.raySeed);
        const double sectorPositiveRay = std::clamp((sectorRayHarmonic + 0.14) * (1.0 / 0.72), 0.0, 1.0);
        const double occupancyThreshold = metrics.baseOccupancyThreshold * (0.40 + 0.60 * sectorPositiveRay);
        if (occupancyDraw >= occupancyThreshold) {
            return contribution;
        }

        const std::uint64_t hashThird = advanceDeterministicImpactHash(hashSecond);
        const double sizeDraw = 0.48 + 0.52 * hashToUnitOpenClosedDouble(hashThird);
        const double targetCoreRadius = maximumTargetCoreRadius * sizeDraw;
        const double supportRadial = std::min(targetCoreRadius * (1.24 * inversePitCoreFraction), 0.94 * marginRadial);
        const double supportTangential =
            std::min(targetCoreRadius * (0.80 * inversePitCoreFraction), 0.94 * marginTangential);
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
            const double interiorWeight = 1.0 - distanceSquared * (inversePitCoreFraction * inversePitCoreFraction);
            contribution.brecciaBoost = std::clamp(0.55 * request.reliefExposure * interiorWeight, 0.0, 0.70);
        }
        return contribution;
    }

    // Bart & Melosh (2007, 2010) ejected angular cleaved boulders: B_max = 0.29 * D^(2/3), radially decaying, balanced.
    // Reject points strictly outside the cell's maximum possible boulder disk BEFORE std::pow and the cleaved kernel.
    constexpr double boulderCoreFraction = 0.44;
    constexpr double inverseBoulderCoreFraction = 1.0 / boulderCoreFraction;
    const double inverseRimRadiusMeters =
        request.inverseRimRadiusMeters > 0.0 ? request.inverseRimRadiusMeters : (1.0 / request.rimRadiusMeters);
    const double maximumSafeSupport = 0.94 * std::min(marginRadial, marginTangential);
    const double upperTargetSupport =
        (0.5 * request.maximumBoulderDiameterMeters * request.sizeScale * metrics.boulderRadialDecay) *
        inverseRimRadiusMeters * inverseBoulderCoreFraction;
    const double upperBoundSupport = std::min(upperTargetSupport, maximumSafeSupport);
    const double localDistanceSquared = deltaRadial * deltaRadial + deltaTangential * deltaTangential;
    if (!(upperBoundSupport > 1.0e-6) || !(localDistanceSquared < upperBoundSupport * upperBoundSupport)) {
        return contribution;
    }

    const std::uint64_t hashThird = advanceDeterministicImpactHash(hashSecond);
    const double sizeDraw = 0.38 + 0.62 * std::pow(hashToUnitOpenClosedDouble(hashThird), 1.35);
    const double supportRadius = std::min(upperTargetSupport * sizeDraw, maximumSafeSupport);
    if (!(supportRadius > 1.0e-6) || !(localDistanceSquared < supportRadius * supportRadius)) {
        return contribution;
    }
    const double inverseSupportRadius = 1.0 / supportRadius;
    double blockHeightFactor = 0.0;
    double rockInterior = 0.0;
    evaluateAngularCleavedBlockKernel(deltaRadial * inverseSupportRadius, deltaTangential * inverseSupportRadius,
                                      boulderCoreFraction, hashThird, blockHeightFactor, rockInterior);
    if (blockHeightFactor == 0.0 && rockInterior == 0.0) {
        return contribution;
    }

    const double actualBoulderDiameterMeters = 2.0 * boulderCoreFraction * supportRadius * request.rimRadiusMeters;
    // DeRivean continuum partially-embedded rock aspect ratio (0.22x exposed height-to-diameter; Bart & Melosh
    // 2007/2010 and Watkins et al. 2019 constrain horizontal diameter B_max and partial burial of ejecta blocks).
    const double boulderHeightMeters =
        std::min(0.22 * actualBoulderDiameterMeters, 0.72 * request.effectiveRimMeters) * request.reliefExposure;
    contribution.elevationDeltaMeters = boulderHeightMeters * blockHeightFactor;
    contribution.boulderCoverage = std::clamp(rockInterior * request.reliefExposure, 0.0, 1.0);
    return contribution;
}

template <std::size_t ringCount>
[[nodiscard]] inline PolarAftermathLayerContribution evaluatePolarAftermathLayerWithTable(
    const PolarAftermathLayerRequest& request, const PolarAftermathLayerTable<ringCount>& table) noexcept {
    if (!(request.reliefExposure > 0.0) || request.normalizedRadius < request.minimumNormalizedRadius ||
        request.normalizedRadius >= request.maximumNormalizedRadius || !(request.rimRadiusMeters > 0.0)) {
        return {};
    }
    const double radialScaled =
        (request.normalizedRadius - request.minimumNormalizedRadius) * table.inverseRadialRingWidth;
    const std::uint32_t ringIndex =
        std::min(static_cast<std::uint32_t>(std::max(radialScaled, 0.0)), static_cast<std::uint32_t>(ringCount - 1U));
    const double localRadialFraction = radialScaled - static_cast<double>(ringIndex);
    return evaluatePolarAftermathLayerWithMetrics(request, ringIndex, table.radialRingWidth, localRadialFraction,
                                                  table.rings[ringIndex]);
}

[[nodiscard]] inline PolarAftermathLayerContribution evaluatePolarAftermathLayer(
    const PolarAftermathLayerRequest& request) noexcept {
    if (!(request.reliefExposure > 0.0) || request.radialRingCount == 0U ||
        request.normalizedRadius < request.minimumNormalizedRadius ||
        request.normalizedRadius >= request.maximumNormalizedRadius || !(request.rimRadiusMeters > 0.0)) {
        return {};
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

    constexpr double twoPi = 2.0 * std::numbers::pi;
    const std::uint32_t sectorCount = std::max<std::uint32_t>(
        8U, static_cast<std::uint32_t>(std::lround((twoPi * ringMidpointRadius) / radialRingWidth)));
    const double sectorWidthRadians = twoPi / static_cast<double>(sectorCount);
    const PolarAftermathRingMetrics metrics{
        .radialProgress = radialProgress,
        .sectorWidthRadians = sectorWidthRadians,
        .sectorArcWidthNormalized = ringMidpointRadius * sectorWidthRadians,
        .baseOccupancyThreshold =
            request.innerOccupancy + radialProgress * (request.outerOccupancy - request.innerOccupancy),
        .boulderRadialDecay = request.isSecondaryPit ? 1.0 : std::pow(1.0 / std::max(ringMidpointRadius, 1.0), 0.72),
        .sectorCount = sectorCount,
    };
    return evaluatePolarAftermathLayerWithMetrics(request, ringIndex, radialRingWidth, localRadialFraction, metrics);
}

} // namespace detail
} // namespace derivean::simulation::crustalImpacts
