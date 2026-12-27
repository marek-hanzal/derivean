#pragma once

#include "surface-relief/fn/EvaluateMagmaCrustVoronoi.hpp"
#include "surface-relief/fn/EvaluateMagmaOceanCrust.hpp"
#include "surface-relief/schema/LocalSurfaceFlowSnapshot.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/common.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceExplorer {
namespace detail {

struct MagmaCrustActivationFactors {
    double crustWeight = 0.0;
    double quenchedCollarWeight = 0.0;
    double baseBeforeCrustKelvin = 0.0;
    double superheatFraction = 0.0;
    double meltoutFraction = 0.0;
    double persistenceWeight = 0.0;
};

[[nodiscard]] inline MagmaCrustActivationFactors computeMagmaCrustActivationFactors(
    double bulkKelvin, double solidusKelvin, double liquidusKelvin, double mobileDepthMeters, double liquidFraction,
    double percolationThreshold, bool hasNearbyMoltenFluid) noexcept {
    const double temperatureRamp =
        magmaCrustSmoothRamp(bulkKelvin, solidusKelvin, solidusKelvin + magmaCrustTemperatureGateSpanKelvin);
    const double depthRamp =
        magmaCrustSmoothRamp(mobileDepthMeters, magmaCrustMinimumDepthMeters, magmaCrustFullDepthMeters);
    const double percolationRamp = magmaCrustSmoothRamp(liquidFraction, std::max(0.0, percolationThreshold - 0.02),
                                                        std::min(1.0, percolationThreshold + 0.08));
    const double crustWeight = temperatureRamp * depthRamp * percolationRamp;
    const double collarWeight =
        hasNearbyMoltenFluid ? magmaCrustSmoothRamp(bulkKelvin, solidusKelvin - magmaCrustQuenchedCollarSpanKelvin,
                                                    solidusKelvin - 60.0) *
                                   (1.0 - crustWeight)
                             : 0.0;
    const double collarFloor = std::min(0.457 * solidusKelvin, bulkKelvin);
    const double meltout = magmaCrustSmoothRamp(bulkKelvin, magmaCrustSuperheatedMeltoutStartKelvin,
                                                magmaCrustSuperheatedMeltoutCompleteKelvin);
    return MagmaCrustActivationFactors{
        .crustWeight = crustWeight,
        .quenchedCollarWeight = collarWeight,
        .baseBeforeCrustKelvin = bulkKelvin + collarWeight * std::min(0.0, collarFloor - bulkKelvin),
        .superheatFraction =
            std::clamp((bulkKelvin - solidusKelvin) / std::max(1.0, liquidusKelvin - solidusKelvin), 0.0, 1.0),
        .meltoutFraction = meltout,
        .persistenceWeight = 1.0 - meltout,
    };
}

[[nodiscard]] inline MagmaCrustVoronoiPlateHit resolveCachedOrEvaluatedMagmaVoronoiHit(
    const CachedMagmaCrustVoronoiHits& cachedHits, std::size_t scaleIndex,
    const MagmaCrustScaleDescriptor& descriptor) noexcept {
    if ((cachedHits.validScaleMask & static_cast<std::uint8_t>(1U << scaleIndex)) != 0U) {
        return cachedHits.scaleHits[scaleIndex];
    }
    return evaluateVoronoiPlate3d(cachedHits.worldMeters, descriptor.cellSizeMeters,
                                  cachedHits.baseSeed ^ descriptor.seedSalt);
}

} // namespace detail

[[nodiscard]] inline double evaluateCachedMagmaCrustElevationDelta(
    const CachedMagmaCrustVoronoiHits& cachedHits, double bulkTemperatureKelvin, double solidusTemperatureKelvin,
    double liquidusTemperatureKelvin, double mobileDepthMeters, double liquidMassFraction,
    double meltPercolationThreshold, double elapsedSeconds, double filterWidthMeters,
    bool hasNearbyMoltenFluid) noexcept {
    if (cachedHits.baseSeed == 0U ||
        !canEvaluateMagmaOceanCrust(bulkTemperatureKelvin, solidusTemperatureKelvin, liquidusTemperatureKelvin,
                                    mobileDepthMeters, hasNearbyMoltenFluid)) {
        return 0.0;
    }
    const auto activation = detail::computeMagmaCrustActivationFactors(
        bulkTemperatureKelvin, solidusTemperatureKelvin, liquidusTemperatureKelvin, mobileDepthMeters,
        liquidMassFraction, meltPercolationThreshold, hasNearbyMoltenFluid);
    if (!(activation.crustWeight > 1.0e-5) || !(activation.persistenceWeight > 1.0e-5)) {
        return 0.0;
    }
    static_cast<void>(filterWidthMeters);
    double elevationSum = 0.0;
    for (std::size_t scaleIndex = 0U; scaleIndex < detail::magmaCrustScaleCascade.size(); ++scaleIndex) {
        const auto& descriptor = detail::magmaCrustScaleCascade[scaleIndex];
        const double elevationVisibility =
            detail::computeScaleDetailVisibility(descriptor, detail::canonicalMagmaElevationFilterWidthMeters);
        if (!(elevationVisibility > 1.0e-4)) {
            continue;
        }
        const auto hit = detail::resolveCachedOrEvaluatedMagmaVoronoiHit(cachedHits, scaleIndex, descriptor);
        const auto evaluated =
            detail::evaluateSingleCrustScaleFromHit(hit, descriptor, 0.0, activation.superheatFraction, elapsedSeconds,
                                                    detail::canonicalMagmaElevationFilterWidthMeters, true);
        elevationSum += descriptor.reliefCombineWeight * evaluated.elevationDeltaMeters;
    }
    return activation.crustWeight * activation.persistenceWeight * elevationSum;
}

// Fast exact magma-crust evaluator directly consuming precomputed Voronoi hits, bypassing TLS lookup and skipping
// Wien photometric exp/log averaging whenever resolved scale visibility already saturates at 1.0.
[[nodiscard]] inline bool applyCachedMagmaCrustToSurfaceValues(
    const CachedMagmaCrustVoronoiHits& cachedHits, glm::dvec3 surfaceDirectionUnit, double planetRadiusMeters,
    std::uint64_t worldCrustSeed, double filterWidthMeters, double bulkTemperatureKelvin,
    double solidusTemperatureKelvin, double liquidusTemperatureKelvin, double mobileDepthMeters,
    double liquidMassFraction, double meltPercolationThreshold, double elapsedSeconds, bool hasNearbyMoltenFluid,
    double& elevationMetersInOut, float& temperatureKelvinInOut, glm::vec3& matteAlbedoRgbInOut,
    float* crustActivityWeightOut = nullptr, float* moltenPlateWeightOut = nullptr) noexcept {
    if (crustActivityWeightOut != nullptr) {
        *crustActivityWeightOut = 0.0f;
    }
    if (moltenPlateWeightOut != nullptr) {
        *moltenPlateWeightOut = 0.0f;
    }
    if (!canEvaluateMagmaOceanCrust(bulkTemperatureKelvin, solidusTemperatureKelvin, liquidusTemperatureKelvin,
                                    mobileDepthMeters, hasNearbyMoltenFluid)) {
        return false;
    }
    const auto activation = detail::computeMagmaCrustActivationFactors(
        bulkTemperatureKelvin, solidusTemperatureKelvin, liquidusTemperatureKelvin, mobileDepthMeters,
        liquidMassFraction, meltPercolationThreshold, hasNearbyMoltenFluid);
    constexpr glm::vec3 darkBasaltRgb{0.048f, 0.045f, 0.043f};
    if (!(activation.crustWeight > 0.0)) {
        if (!(activation.quenchedCollarWeight > 1.0e-5)) {
            return false;
        }
        temperatureKelvinInOut = static_cast<float>(std::max(1.0, activation.baseBeforeCrustKelvin));
        matteAlbedoRgbInOut =
            glm::mix(matteAlbedoRgbInOut, darkBasaltRgb, static_cast<float>(0.65 * activation.quenchedCollarWeight));
        if (crustActivityWeightOut != nullptr) {
            *crustActivityWeightOut = static_cast<float>(activation.quenchedCollarWeight);
        }
        return true;
    }

    const double clampedFilter = std::max(0.25, filterWidthMeters);
    double totalVisibility = 0.0;
    double peakRift = 0.0;
    double founderingNumerator = 0.0;
    double ageNumerator = 0.0;
    double weightDenominator = 0.0;
    double elevationSum = 0.0;
    if (cachedHits.baseSeed != 0U && activation.persistenceWeight > 1.0e-5) {
        for (std::size_t scaleIndex = 0U; scaleIndex < detail::magmaCrustScaleCascade.size(); ++scaleIndex) {
            const auto& descriptor = detail::magmaCrustScaleCascade[scaleIndex];
            const double visibility = detail::computeScaleDetailVisibility(descriptor, clampedFilter);
            const double elevationVisibility =
                detail::computeScaleDetailVisibility(descriptor, detail::canonicalMagmaElevationFilterWidthMeters);
            if (!(visibility > 1.0e-4) && !(elevationVisibility > 1.0e-4)) {
                continue;
            }
            const auto hit = detail::resolveCachedOrEvaluatedMagmaVoronoiHit(cachedHits, scaleIndex, descriptor);
            const auto scaleResult = detail::evaluateSingleCrustScaleFromHit(
                hit, descriptor, visibility, activation.superheatFraction, elapsedSeconds, clampedFilter, false);
            totalVisibility += scaleResult.detailVisibility;
            peakRift = std::max(peakRift, descriptor.riftCombineWeight * scaleResult.riftFactor);
            const double sampleWeight = descriptor.founderingAndAgeWeight * scaleResult.detailVisibility;
            founderingNumerator += sampleWeight * scaleResult.founderingHotFraction;
            ageNumerator += sampleWeight * scaleResult.slabCrustAgeUnit;
            weightDenominator += sampleWeight;
            elevationSum += descriptor.reliefCombineWeight * scaleResult.elevationDeltaMeters;
        }
    }

    if (cachedHits.baseSeed == 0U || activation.persistenceWeight <= 1.0e-5 || totalVisibility < 1.0) {
        const ScopedMagmaCrustVoronoiCache voronoiScope(cachedHits.baseSeed != 0U ? &cachedHits : nullptr);
        const MagmaOceanCrustSample fallback = evaluateMagmaOceanCrust(
            MagmaOceanCrustQuery{
                .surfaceDirectionUnit = surfaceDirectionUnit,
                .planetRadiusMeters = planetRadiusMeters,
                .bulkTemperatureKelvin = bulkTemperatureKelvin,
                .solidusTemperatureKelvin = solidusTemperatureKelvin,
                .liquidusTemperatureKelvin = liquidusTemperatureKelvin,
                .mobileDepthMeters = mobileDepthMeters,
                .liquidMassFraction = liquidMassFraction,
                .meltPercolationThreshold = meltPercolationThreshold,
                .elapsedSeconds = elapsedSeconds,
                .filterWidthMeters = clampedFilter,
                .worldCrustSeed = worldCrustSeed,
                .hasNearbyMoltenFluid = hasNearbyMoltenFluid,
            },
            matteAlbedoRgbInOut);
        if (!(fallback.crustActivityWeight > 1.0e-5f)) {
            return false;
        }
        elevationMetersInOut += fallback.elevationDeltaMeters;
        temperatureKelvinInOut = fallback.surfaceTemperatureKelvin;
        matteAlbedoRgbInOut = fallback.matteAlbedoRgb;
        if (crustActivityWeightOut != nullptr) {
            *crustActivityWeightOut = fallback.crustActivityWeight;
        }
        if (moltenPlateWeightOut != nullptr) {
            *moltenPlateWeightOut = fallback.moltenPlateWeight;
        }
        return true;
    }

    const double baseRiftKelvin = bulkTemperatureKelvin * (0.95 + 0.05 * activation.superheatFraction);
    const double riftKelvin = 1.0 / ((1.0 / std::max(baseRiftKelvin, 1.0)) +
                                     magmaCrustRiftMeanCoolingInverseKelvin * activation.persistenceWeight);
    const double baseFloor =
        std::min(solidusTemperatureKelvin * (0.436 + 0.100 * activation.superheatFraction), riftKelvin);
    const double baseCeiling =
        std::min(solidusTemperatureKelvin * (0.650 + 0.150 * activation.superheatFraction), riftKelvin);
    const double floorKelvin = baseFloor + activation.meltoutFraction * (riftKelvin - baseFloor);
    const double ceilingKelvin = baseCeiling + activation.meltoutFraction * (riftKelvin - baseCeiling);
    const double meanAge = 0.72 - 0.14 * activation.superheatFraction;
    const double foundering =
        weightDenominator > 1.0e-5 ? std::clamp(founderingNumerator / weightDenominator, 0.0, 1.0) : 0.0;
    const double age = weightDenominator > 1.0e-5 ? std::clamp(ageNumerator / weightDenominator, 0.0, 1.0) : meanAge;
    const double skinKelvin = ceilingKelvin - age * (ceilingKelvin - floorKelvin);
    const double baseFounderingKelvin = bulkTemperatureKelvin * (0.86 + 0.09 * activation.superheatFraction);
    const double founderingTarget =
        baseFounderingKelvin + activation.meltoutFraction * (riftKelvin - baseFounderingKelvin);
    const double hotCrustKelvin = skinKelvin + foundering * std::max(0.0, founderingTarget - skinKelvin);
    const double resolvedKelvin =
        hotCrustKelvin + std::clamp(peakRift, 0.0, 1.0) * std::max(0.0, riftKelvin - hotCrustKelvin);
    const double finalKelvin =
        activation.baseBeforeCrustKelvin + activation.crustWeight * (resolvedKelvin - activation.baseBeforeCrustKelvin);
    const double localExposed = std::clamp(std::max(peakRift, foundering), 0.0, 1.0);
    const float exposedFraction =
        static_cast<float>(std::clamp(localExposed + activation.meltoutFraction * (1.0 - localExposed), 0.0, 1.0));
    const float activityWeight =
        static_cast<float>(std::max(activation.crustWeight, 0.65 * activation.quenchedCollarWeight));
    if (!(activityWeight > 1.0e-5f)) {
        return false;
    }
    constexpr glm::vec3 scoriaRgb{0.064f, 0.053f, 0.047f};
    elevationMetersInOut += activation.crustWeight * activation.persistenceWeight * elevationSum;
    temperatureKelvinInOut = static_cast<float>(std::max(1.0, finalKelvin));
    matteAlbedoRgbInOut =
        glm::mix(matteAlbedoRgbInOut, glm::mix(darkBasaltRgb, scoriaRgb, exposedFraction), activityWeight);
    if (crustActivityWeightOut != nullptr) {
        *crustActivityWeightOut = activityWeight;
    }
    if (moltenPlateWeightOut != nullptr) {
        *moltenPlateWeightOut = static_cast<float>(activation.crustWeight);
    }
    return true;
}

} // namespace derivean::engine::surfaceExplorer
