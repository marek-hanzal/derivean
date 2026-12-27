#include "surface-relief/fn/EvaluateMagmaOceanCrust.hpp"

#include "surface-relief/fn/InternalMagmaCrustVoronoi.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/common.hpp>

namespace derivean::engine::surfaceExplorer {
namespace {

// Exact two-component visible-band (555 nm, c_2 = hc / (lambda * k_B) ~ 26,000 K) Wien photometric area average over
// chilled basalt plates (area 1 - exposedArea, crustSkinKelvin) and exposed incandescent magma (exposedArea,
// incandescentRiftKelvin). Shared identically by photometricAreaAverageOnly metering and far-LOD detail fade-out so
// luminance stays continuous across near/mid/far LOD and exposure rays.
[[nodiscard]] double computePhotometricAreaAverageTemperatureKelvin(double crustSkinKelvin,
                                                                    double incandescentRiftKelvin,
                                                                    double exposedArea) noexcept {
    constexpr double wienVisibleBandConstantKelvin = 26'000.0;
    const double safeRiftKelvin = std::max(incandescentRiftKelvin, 1.0);
    const double safeCrustKelvin = std::clamp(crustSkinKelvin, 1.0, safeRiftKelvin);
    const double clampedExposed = std::clamp(exposedArea, 0.0, 1.0);
    if (clampedExposed >= 1.0 - 1.0e-9 || safeCrustKelvin >= safeRiftKelvin - 1.0e-6) {
        return safeRiftKelvin;
    }
    if (clampedExposed <= 1.0e-9) {
        return safeCrustKelvin;
    }
    const double relativeCrustRadiance =
        std::exp(wienVisibleBandConstantKelvin * ((1.0 / safeRiftKelvin) - (1.0 / safeCrustKelvin)));
    const double effectiveAreaFactor =
        std::clamp(clampedExposed + (1.0 - clampedExposed) * relativeCrustRadiance, 1.0e-12, 1.0);
    const double denominator = 1.0 - (safeRiftKelvin * std::log(effectiveAreaFactor)) / wienVisibleBandConstantKelvin;
    if (!(denominator > 1.0e-6)) {
        return safeCrustKelvin;
    }
    return std::clamp(safeRiftKelvin / denominator, safeCrustKelvin, safeRiftKelvin);
}

} // namespace

MagmaOceanCrustSample evaluateMagmaOceanCrust(const MagmaOceanCrustQuery& query,
                                              glm::vec3 baseMatteAlbedoRgb) noexcept {
    MagmaOceanCrustSample result{0.0, static_cast<float>(std::max(0.0, query.bulkTemperatureKelvin)),
                                 baseMatteAlbedoRgb, 0.0f, 0.0f};
    if (!canEvaluateMagmaOceanCrust(query.bulkTemperatureKelvin, query.solidusTemperatureKelvin,
                                    query.liquidusTemperatureKelvin, query.mobileDepthMeters,
                                    query.hasNearbyMoltenFluid)) {
        return result;
    }

    // On static chunks crossing a lava-lake shoreline with authoritative nearby molten fluid, bilinearly interpolated
    // sub-solidus collar cells [solidus - 320 K, solidus] represent quenched solid basalt shore margins and must never
    // outshine the molten lake. Isolated dry solid rock (hasNearbyMoltenFluid == false) receives exact 0.000000 change.
    const double temperatureWeight =
        magmaCrustSmoothRamp(query.bulkTemperatureKelvin, query.solidusTemperatureKelvin,
                             query.solidusTemperatureKelvin + magmaCrustTemperatureGateSpanKelvin);
    const double depthWeight =
        magmaCrustSmoothRamp(query.mobileDepthMeters, magmaCrustMinimumDepthMeters, magmaCrustFullDepthMeters);
    const double percolationWeight =
        magmaCrustSmoothRamp(query.liquidMassFraction, std::max(0.0, query.meltPercolationThreshold - 0.02),
                             std::min(1.0, query.meltPercolationThreshold + 0.08));
    const double crustWeight = temperatureWeight * depthWeight * percolationWeight;
    const double quenchedCollarWeight =
        query.hasNearbyMoltenFluid
            ? magmaCrustSmoothRamp(query.bulkTemperatureKelvin,
                                   query.solidusTemperatureKelvin - magmaCrustQuenchedCollarSpanKelvin,
                                   query.solidusTemperatureKelvin - 60.0) *
                  (1.0 - crustWeight)
            : 0.0;
    const double quenchedCollarTargetKelvin =
        std::min(0.457 * query.solidusTemperatureKelvin, query.bulkTemperatureKelvin);
    const double baseBeforeCrustKelvin =
        query.bulkTemperatureKelvin +
        quenchedCollarWeight * std::min(0.0, quenchedCollarTargetKelvin - query.bulkTemperatureKelvin);
    constexpr glm::vec3 chilledBasaltAlbedoRgb{0.048f, 0.045f, 0.043f};
    if (!(crustWeight > 0.0)) {
        if (quenchedCollarWeight > 0.0) {
            result.surfaceTemperatureKelvin = static_cast<float>(std::max(1.0, baseBeforeCrustKelvin));
            result.unblendedCrustAlbedoRgb = chilledBasaltAlbedoRgb;
            result.matteAlbedoRgb =
                glm::mix(baseMatteAlbedoRgb, chilledBasaltAlbedoRgb, static_cast<float>(0.65 * quenchedCollarWeight));
            result.crustActivityWeight = static_cast<float>(quenchedCollarWeight);
        }
        return result;
    }

    const double superheatFraction =
        std::clamp((query.bulkTemperatureKelvin - query.solidusTemperatureKelvin) /
                       std::max(1.0, query.liquidusTemperatureKelvin - query.solidusTemperatureKelvin),
                   0.0, 1.0);
    // Preserve chilled basaltic crust plates across 1,500..2,600 K, then smoothly melt out all solid plates
    // across 2,600..3,200 K so supercritical magma oceans (3,200..4,000 K) expose 100% bare incandescent magma
    // consistent with silicate-vapor radiative transfer.
    const double superheatedMeltoutFraction =
        magmaCrustSmoothRamp(query.bulkTemperatureKelvin, magmaCrustSuperheatedMeltoutStartKelvin,
                             magmaCrustSuperheatedMeltoutCompleteKelvin);
    const double platePersistenceWeight = 1.0 - superheatedMeltoutFraction;
    constexpr glm::vec3 hotMagmaScoriaAlbedoRgb{0.064f, 0.053f, 0.047f};
    const double baseExposedArea = std::clamp(0.11 + 0.11 * superheatFraction, 0.05, 0.25);
    const double exposedArea = baseExposedArea + superheatedMeltoutFraction * (1.0 - baseExposedArea);
    const double baseRiftKelvin = query.bulkTemperatureKelvin * (0.95 + 0.05 * superheatFraction);
    const double riftSkinCoolingShift = magmaCrustRiftMeanCoolingInverseKelvin * platePersistenceWeight;
    const double incandescentRiftKelvin = 1.0 / ((1.0 / std::max(baseRiftKelvin, 1.0)) + riftSkinCoolingShift);
    const double baseChilledFloorKelvin =
        std::min(query.solidusTemperatureKelvin * (0.436 + 0.100 * superheatFraction), incandescentRiftKelvin);
    const double baseYoungCrustCeilingKelvin =
        std::min(query.solidusTemperatureKelvin * (0.650 + 0.150 * superheatFraction), incandescentRiftKelvin);
    const double chilledFloorKelvin =
        baseChilledFloorKelvin + superheatedMeltoutFraction * (incandescentRiftKelvin - baseChilledFloorKelvin);
    const double youngCrustCeilingKelvin =
        baseYoungCrustCeilingKelvin +
        superheatedMeltoutFraction * (incandescentRiftKelvin - baseYoungCrustCeilingKelvin);
    const double meanAgeUnit = 0.72 - 0.14 * superheatFraction;
    const double meanCrustSkinKelvin =
        youngCrustCeilingKelvin - meanAgeUnit * (youngCrustCeilingKelvin - chilledFloorKelvin);
    const double photometricMeanKelvin =
        computePhotometricAreaAverageTemperatureKelvin(meanCrustSkinKelvin, incandescentRiftKelvin, exposedArea);
    if (query.photometricAreaAverageOnly || platePersistenceWeight <= 1.0e-5) {
        const float crustWeightFloat = static_cast<float>(std::max(crustWeight, 0.65 * quenchedCollarWeight));
        result.surfaceTemperatureKelvin = static_cast<float>(
            std::max(1.0, baseBeforeCrustKelvin + crustWeight * (photometricMeanKelvin - baseBeforeCrustKelvin)));
        const glm::vec3 unblendedCrustAlbedoRgb =
            glm::mix(chilledBasaltAlbedoRgb, hotMagmaScoriaAlbedoRgb, static_cast<float>(exposedArea));
        result.unblendedCrustAlbedoRgb = unblendedCrustAlbedoRgb;
        result.matteAlbedoRgb = glm::mix(baseMatteAlbedoRgb, unblendedCrustAlbedoRgb, crustWeightFloat);
        result.crustActivityWeight = crustWeightFloat;
        result.exposedMagmaFraction = static_cast<float>(exposedArea);
        result.moltenPlateWeight = static_cast<float>(crustWeight);
        return result;
    }

    const glm::dvec3 worldMeters = query.surfaceDirectionUnit * std::max(query.planetRadiusMeters, 10'000.0);
    const double filterWidthMeters = std::max(0.25, query.filterWidthMeters);
    const std::uint64_t seed = query.worldCrustSeed != 0U ? query.worldCrustSeed : 0x4D41474D413031ULL;

    double visibilitySum = 0.0;
    double combinedRift = 0.0;
    double weightedFoundering = 0.0;
    double weightedAge = 0.0;
    double attributeWeightSum = 0.0;
    double totalElevationDelta = 0.0;
    for (const detail::MagmaCrustScaleDescriptor& descriptor : detail::magmaCrustScaleCascade) {
        const detail::MagmaCrustScaleEvaluation evaluated = detail::evaluateSingleCrustScale(
            worldMeters, descriptor, superheatFraction, query.elapsedSeconds, filterWidthMeters, seed);
        visibilitySum += evaluated.detailVisibility;
        combinedRift = std::max(combinedRift, descriptor.riftCombineWeight * evaluated.riftFactor);
        const double attributeWeight = descriptor.founderingAndAgeWeight * evaluated.detailVisibility;
        weightedFoundering += attributeWeight * evaluated.founderingHotFraction;
        weightedAge += attributeWeight * evaluated.slabCrustAgeUnit;
        attributeWeightSum += attributeWeight;
        totalElevationDelta += descriptor.reliefCombineWeight * evaluated.elevationDeltaMeters;
    }

    const double combinedFoundering =
        attributeWeightSum > 1.0e-5 ? std::clamp(weightedFoundering / attributeWeightSum, 0.0, 1.0) : 0.0;
    const double combinedAge =
        attributeWeightSum > 1.0e-5 ? std::clamp(weightedAge / attributeWeightSum, 0.0, 1.0) : meanAgeUnit;
    const double crustSkinKelvin =
        youngCrustCeilingKelvin - combinedAge * (youngCrustCeilingKelvin - chilledFloorKelvin);
    const double baseFounderingTargetKelvin = query.bulkTemperatureKelvin * (0.86 + 0.09 * superheatFraction);
    const double founderingTargetKelvin =
        baseFounderingTargetKelvin + superheatedMeltoutFraction * (incandescentRiftKelvin - baseFounderingTargetKelvin);
    const double founderingKelvin =
        crustSkinKelvin + combinedFoundering * std::max(0.0, founderingTargetKelvin - crustSkinKelvin);
    const double resolvedTemperatureKelvin =
        founderingKelvin +
        std::clamp(combinedRift, 0.0, 1.0) * std::max(0.0, incandescentRiftKelvin - founderingKelvin);

    const double clampedVisibility = std::clamp(visibilitySum, 0.0, 1.0);
    double targetTemperatureKelvin = resolvedTemperatureKelvin;
    if (clampedVisibility < 1.0) {
        // Blend far-LOD samples directly to the same 555 nm Wien photometric mean used by exposure metering so
        // brightness stays invariant across LOD transitions with zero 23x-168x luminance cliff.
        targetTemperatureKelvin =
            photometricMeanKelvin + clampedVisibility * (resolvedTemperatureKelvin - photometricMeanKelvin);
    }
    const double finalTemperatureKelvin =
        baseBeforeCrustKelvin + crustWeight * (targetTemperatureKelvin - baseBeforeCrustKelvin);

    const double localExposedMagma = std::clamp(std::max(combinedRift, combinedFoundering), 0.0, 1.0);
    const double visibilityBlendedExposedMagma = exposedArea + clampedVisibility * (localExposedMagma - exposedArea);
    const float exposedMagma = static_cast<float>(std::clamp(
        visibilityBlendedExposedMagma + superheatedMeltoutFraction * (1.0 - visibilityBlendedExposedMagma), 0.0, 1.0));
    const float crustWeightFloat = static_cast<float>(std::max(crustWeight, 0.65 * quenchedCollarWeight));
    result.elevationDeltaMeters = crustWeight * platePersistenceWeight * totalElevationDelta;
    result.surfaceTemperatureKelvin = static_cast<float>(std::max(1.0, finalTemperatureKelvin));
    const glm::vec3 unblendedCrustAlbedoRgb = glm::mix(chilledBasaltAlbedoRgb, hotMagmaScoriaAlbedoRgb, exposedMagma);
    result.unblendedCrustAlbedoRgb = unblendedCrustAlbedoRgb;
    result.matteAlbedoRgb = glm::mix(baseMatteAlbedoRgb, unblendedCrustAlbedoRgb, crustWeightFloat);
    result.crustActivityWeight = crustWeightFloat;
    result.exposedMagmaFraction = exposedMagma;
    result.moltenPlateWeight = static_cast<float>(crustWeight);
    return result;
}

} // namespace derivean::engine::surfaceExplorer
