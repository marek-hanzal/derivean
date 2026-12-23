#include "surface-relief/fn/EvaluateOceanAndSeaIceSurface.hpp"

#include "column-hydrosphere/constant/ColumnHydrosphereConstants.hpp"
#include "surface-relief/fn/EvaluateMagmaOceanCrust.hpp"

#include <algorithm>
#include <cmath>
#include <glm/common.hpp>

namespace derivean::engine::surfaceExplorer {
namespace {

// Pure liquid water spectral absorption coefficients a_w(lambda) [m^-1] measured by Pope & Fry (1997), Applied Optics
// 36(33), 8710-8723 (DOI 10.1364/AO.36.008710; docs/credits.md): 650 nm = 0.340, 530 nm = 0.0434, 440 nm = 0.00635.
constexpr double popeFryAbsorptionRedPerMeter = 0.340;
constexpr double popeFryAbsorptionGreenPerMeter = 0.0434;
constexpr double popeFryAbsorptionBluePerMeter = 0.00635;

// Pure deep-ocean volume backscatter + sky-reflected Lambertian-equivalent linear sRGB reflectance matching Earth's
// ~0.06 open-ocean Bond albedo (Y ≈ 0.052, unweighted mean ≈ 0.071) and bright turquoise shallow-shelf scatter.
constexpr glm::vec3 deepOceanVolumeScatterRgb{0.015f, 0.054f, 0.145f};
constexpr glm::vec3 shallowShelfScatterRgb{0.028f, 0.165f, 0.215f};

// Perovich (1996) CRREL Monograph 96-1 linear sRGB display reflectance for bare/melting pack ice (~0.50 Bond,
// Y ≈ 0.525) vs cold snow-covered consolidated pack ice (~0.62 Bond, Y ≈ 0.631) and turquoise-blue fractured floe rims.
constexpr glm::vec3 meltingSeaIceAlbedoRgb{0.44f, 0.54f, 0.62f};
constexpr glm::vec3 coldSnowSeaIceAlbedoRgb{0.58f, 0.64f, 0.70f};
constexpr glm::vec3 fracturedIceEdgeAlbedoRgb{0.20f, 0.48f, 0.60f};

// Lekner & Dorf (1988) Applied Optics 27(7) 1278-1280 thin liquid-water film (n_l = 1.333) internal-reflection wet
// diffuse darkening parameters: normal air-water Fresnel reflectance R_l = ((n - 1) / (n + 1))^2 and diffuse total
// internal reflection probability p = 0.475 (docs/credits.md).
constexpr double leknerDorfAirWaterFresnelReflectance = 0.02037;
constexpr double leknerDorfDiffuseInternalReflectionProbability = 0.475;

// Koepke (1984) Applied Optics 23(11) 1816-1824 fresh dense breaking sea-foam visible reflectance (~0.55 linear
// luminance, cool aerated cyan-white tint; docs/credits.md).
constexpr glm::vec3 koepkeFreshWhitecapFoamAlbedoRgb{0.53f, 0.56f, 0.58f};

// DeRivean continuum-closure coastal swash band built on Stockdon et al. (2006) Eqs. (18-19) (H_0 * L_0)^(1/2)
// run-up scaling under a constant-steepness wind-sea reduction (0.40 * H_s) plus a 0.35 m calm capillary fringe,
// capped at 3.0 m above equilibrium waterline.
constexpr double calmShorelineCapillaryWettingHeightMeters = 0.35;
constexpr double coastalSwashWaveHeightRunupSlope = 0.40;
constexpr double maximumCoastalSwashBandHeightMeters = 3.0;

} // namespace

glm::vec3 evaluateLeknerDorfWetRockAlbedoRgb(const glm::vec3& dryRockAlbedoRgb, double wetnessFraction) noexcept {
    if (!std::isfinite(wetnessFraction) || !(wetnessFraction > 0.0)) {
        return dryRockAlbedoRgb;
    }
    const double clampedWetness = std::clamp(wetnessFraction, 0.0, 1.0);
    constexpr double numeratorScale =
        (1.0 - leknerDorfAirWaterFresnelReflectance) * (1.0 - leknerDorfDiffuseInternalReflectionProbability);
    const auto sanitizeChannel = [](float dryChannel) noexcept -> float {
        return std::isfinite(dryChannel) ? std::clamp(dryChannel, 0.0f, 1.0f) : 0.0f;
    };
    const auto darkenChannel = [](float clampedDryFloat) noexcept -> float {
        const double clampedDry = static_cast<double>(clampedDryFloat);
        const double wetChannel =
            (numeratorScale * clampedDry) / (1.0 - leknerDorfDiffuseInternalReflectionProbability * clampedDry);
        return static_cast<float>(std::clamp(wetChannel, 0.0, 1.0));
    };
    const glm::vec3 sanitizedDryAlbedoRgb{
        sanitizeChannel(dryRockAlbedoRgb.r),
        sanitizeChannel(dryRockAlbedoRgb.g),
        sanitizeChannel(dryRockAlbedoRgb.b),
    };
    const glm::vec3 wetAlbedoRgb{
        darkenChannel(sanitizedDryAlbedoRgb.r),
        darkenChannel(sanitizedDryAlbedoRgb.g),
        darkenChannel(sanitizedDryAlbedoRgb.b),
    };
    return glm::mix(sanitizedDryAlbedoRgb, wetAlbedoRgb, static_cast<float>(clampedWetness));
}

glm::vec3 evaluateKoepkeWhitecapFoamAlbedoRgb(const glm::vec3& waterAlbedoRgb, double breakingFraction) noexcept {
    if (!std::isfinite(breakingFraction) || !(breakingFraction > 0.0)) {
        return waterAlbedoRgb;
    }
    const float clampedBreaking = static_cast<float>(std::clamp(breakingFraction, 0.0, 1.0));
    return glm::clamp(glm::mix(waterAlbedoRgb, koepkeFreshWhitecapFoamAlbedoRgb, clampedBreaking), glm::vec3{0.004f},
                      glm::vec3{0.95f});
}

void applyCoastalSwashWetRockAlbedo(glm::vec3& dryRockAlbedoRgbInOut, double heightAboveWaterlineMeters,
                                    double localSignificantWaveHeightMeters, double shoreWetnessWeight) noexcept {
    if (!std::isfinite(heightAboveWaterlineMeters) || heightAboveWaterlineMeters < 0.0 ||
        !std::isfinite(shoreWetnessWeight) || !(shoreWetnessWeight > 1.0e-4)) {
        return;
    }
    const double safeWaveHeightMeters =
        (std::isfinite(localSignificantWaveHeightMeters) && localSignificantWaveHeightMeters > 0.0)
            ? localSignificantWaveHeightMeters
            : 0.0;
    const double swashBandMeters =
        std::clamp(calmShorelineCapillaryWettingHeightMeters + coastalSwashWaveHeightRunupSlope * safeWaveHeightMeters,
                   calmShorelineCapillaryWettingHeightMeters, maximumCoastalSwashBandHeightMeters);
    if (heightAboveWaterlineMeters >= swashBandMeters) {
        return;
    }
    const double verticalFade = 1.0 - magmaCrustSmoothRamp(heightAboveWaterlineMeters, 0.0, swashBandMeters);
    const double effectiveWetness = std::clamp(shoreWetnessWeight * verticalFade, 0.0, 1.0);
    dryRockAlbedoRgbInOut = evaluateLeknerDorfWetRockAlbedoRgb(dryRockAlbedoRgbInOut, effectiveWetness);
}

glm::vec3 evaluateSeaIceTopAlbedoRgb(double surfaceTemperatureKelvin) noexcept {
    const double coldSnowWeight =
        1.0 - magmaCrustSmoothRamp(surfaceTemperatureKelvin,
                                   simulation::columnHydrosphere::seaIceColdSnowAlbedoTemperatureKelvin,
                                   simulation::columnHydrosphere::seaIceSeawaterFreezingPointKelvin);
    return glm::mix(meltingSeaIceAlbedoRgb, coldSnowSeaIceAlbedoRgb, static_cast<float>(coldSnowWeight));
}

glm::vec3 evaluatePopeFryWaterAlbedoRgb(const glm::vec3& seabedAlbedoRgb, double waterDepthMeters,
                                        double seabedWetnessFraction) noexcept {
    if (!(waterDepthMeters > 0.0) || !std::isfinite(waterDepthMeters)) {
        return seabedAlbedoRgb;
    }
    const glm::vec3 submergedSeabedAlbedoRgb =
        evaluateLeknerDorfWetRockAlbedoRgb(seabedAlbedoRgb, seabedWetnessFraction);
    const double clampedDepth = std::min(waterDepthMeters, 1.0e4);
    const double twoWayOpticalPath = 2.0 * clampedDepth;
    const float transmittanceRed = static_cast<float>(std::exp(-popeFryAbsorptionRedPerMeter * twoWayOpticalPath));
    const float transmittanceGreen = static_cast<float>(std::exp(-popeFryAbsorptionGreenPerMeter * twoWayOpticalPath));
    const float transmittanceBlue = static_cast<float>(std::exp(-popeFryAbsorptionBluePerMeter * twoWayOpticalPath));
    const glm::vec3 seabedTransmittance{transmittanceRed, transmittanceGreen, transmittanceBlue};

    // Smoothly transition water-column volume backscatter from bright turquoise coastal scatter over shallow shelves
    // to deep sapphire abyssal ocean reflectance while keeping exact continuity at depth == 0.0 m.
    const float depthTransition = static_cast<float>(1.0 - std::exp(-clampedDepth / 35.0));
    const glm::vec3 waterColumnScatter = glm::mix(shallowShelfScatterRgb, deepOceanVolumeScatterRgb, depthTransition);
    const glm::vec3 waterReturn =
        submergedSeabedAlbedoRgb * seabedTransmittance + waterColumnScatter * (glm::vec3{1.0f} - seabedTransmittance);
    return glm::clamp(waterReturn, glm::vec3{0.004f}, glm::vec3{0.95f});
}

glm::vec3 evaluateOrbitalWaterAndIceAlbedoRgb(const glm::vec3& seabedAlbedoRgb, double waterDepthMeters,
                                              double surfaceIceFraction, double surfaceTemperatureKelvin) noexcept {
    if (!(waterDepthMeters > 0.0) || !std::isfinite(waterDepthMeters)) {
        return seabedAlbedoRgb;
    }
    const glm::vec3 waterAlbedo = evaluatePopeFryWaterAlbedoRgb(seabedAlbedoRgb, waterDepthMeters);
    const double clampedIceFraction =
        std::isfinite(surfaceIceFraction) ? std::clamp(surfaceIceFraction, 0.0, 1.0) : 0.0;
    if (!(clampedIceFraction > 0.0)) {
        return waterAlbedo;
    }
    const glm::vec3 seaIceAlbedo = evaluateSeaIceTopAlbedoRgb(surfaceTemperatureKelvin);
    return glm::mix(waterAlbedo, seaIceAlbedo, static_cast<float>(clampedIceFraction));
}

void resolveSeaIceFloeSurfaceAlbedoRgb(double surfaceTemperatureKelvin, double localIceFraction, double iceMarginTaper,
                                       double albedoWeightSum, double totalCascadeAlbedoWeight,
                                       double combinedAlbedoFloeCoverage, double combinedEdgeMask, double meanRoughness,
                                       const glm::vec3& waterAlbedoRgb, glm::vec3& matteAlbedoRgbInOut,
                                       OceanAndSeaIceSurfaceDecomposition* decompositionOut) noexcept {
    const glm::vec3 seaIceTopAlbedo = evaluateSeaIceTopAlbedoRgb(surfaceTemperatureKelvin);
    // Smoothly band-limit Voronoi floe albedo toward localIceFraction across far LODs (zero pop or aliasing).
    const double albedoVisibility =
        totalCascadeAlbedoWeight > 0.0 ? std::clamp(albedoWeightSum / totalCascadeAlbedoWeight, 0.0, 1.0) : 0.0;
    const double bandLimitedFloePresence = albedoWeightSum > 1.0e-5
                                               ? std::clamp(combinedAlbedoFloeCoverage / albedoWeightSum, 0.0, 1.0)
                                               : localIceFraction;
    const double resolvedFloeBlend =
        std::clamp(localIceFraction + albedoVisibility * (bandLimitedFloePresence - localIceFraction), 0.0, 1.0) *
        iceMarginTaper;
    const float edgeHighlightWeight =
        static_cast<float>(std::clamp(combinedEdgeMask * 0.75 * iceMarginTaper, 0.0, 0.65));
    const float roughnessTone =
        static_cast<float>(std::clamp(1.0 + 0.08 * albedoVisibility * meanRoughness, 0.90, 1.08));
    const glm::vec3 floeSurfaceAlbedo =
        glm::mix(glm::clamp(seaIceTopAlbedo * roughnessTone, glm::vec3{0.05f}, glm::vec3{0.92f}),
                 fracturedIceEdgeAlbedoRgb, edgeHighlightWeight);
    if (decompositionOut != nullptr) {
        decompositionOut->seaIceBlendWeight = static_cast<float>(resolvedFloeBlend);
        decompositionOut->seaIceSurfaceAlbedoRgb = floeSurfaceAlbedo;
    }
    matteAlbedoRgbInOut = glm::mix(waterAlbedoRgb, floeSurfaceAlbedo, static_cast<float>(resolvedFloeBlend));
}

} // namespace derivean::engine::surfaceExplorer
