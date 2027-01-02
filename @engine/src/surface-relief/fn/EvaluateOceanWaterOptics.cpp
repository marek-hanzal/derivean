#include "surface-relief/fn/EvaluateOceanAndSeaIceSurface.hpp"

#include "column-hydrosphere/constant/ColumnHydrosphereConstants.hpp"
#include "fast-mathematics/fn/FastExponential.hpp"
#include "surface-relief/fn/SmoothSurfaceRamp.hpp"
#include "surface-relief/fn/SurfaceOpticalPropertiesHelpers.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <glm/common.hpp>

namespace derivean::engine::surfaceExplorer {
namespace {

// Pure liquid water spectral absorption coefficients a_w(lambda) [m^-1] measured by Pope & Fry (1997), Applied Optics
// 36(33), 8710-8723 (DOI 10.1364/AO.36.008710; docs/credits.md): 650 nm = 0.340, 530 nm = 0.0434, 440 nm = 0.00635.
constexpr double popeFryAbsorptionRedPerMeter = 0.340;
constexpr double popeFryAbsorptionGreenPerMeter = 0.0434;
constexpr double popeFryAbsorptionBluePerMeter = 0.00635;

// Physical Case-1 pure liquid water subsurface water-leaving volume reflectance in linear sRGB, strictly separate from
// air-water dielectric Fresnel sky reflection (Morel & Prieur 1977; Gordon et al. 1988; Mobley 1994; Pope & Fry 1997;
// docs/credits.md): smoothly separates clear coastal shelf turquoise (0-60 m), continental shelf (~200 m), mid-ocean
// ridge (~2.5 km), abyssal plain (~4.5 km), and hadal trench (~8-10 km) water-column return while keeping Earth's
// ~0.06 orbital open-ocean Bond albedo intact.
constexpr glm::vec3 shallowShelfSubsurfaceScatterRgb{0.0090f, 0.0480f, 0.0700f};
constexpr glm::vec3 continentalShelfSubsurfaceScatterRgb{0.0052f, 0.0275f, 0.0495f};
constexpr glm::vec3 midOceanRidgeSubsurfaceScatterRgb{0.0024f, 0.0135f, 0.0325f};
constexpr glm::vec3 abyssalPlainSubsurfaceScatterRgb{0.0016f, 0.0080f, 0.0225f};
constexpr glm::vec3 hadalTrenchSubsurfaceScatterRgb{0.0010f, 0.0040f, 0.0120f};

// Hemisphere-averaged dielectric air-water sky-reflection contribution added strictly for orbital globe and flat-map
// views (which do not run the 3D surface Fresnel sky-dome pass) so open oceans preserve Earth's ~0.06 Bond albedo.
constexpr glm::vec3 orbitalFresnelSkyContributionRgb{0.013f, 0.043f, 0.118f};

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
    return glm::clamp(glm::mix(waterAlbedoRgb, koepkeFreshWhitecapFoamAlbedoRgb, clampedBreaking), glm::vec3{0.0015f},
                      glm::vec3{0.95f});
}

void applyCoastalSwashWetRockAlbedo(glm::vec3& dryRockAlbedoRgbInOut, double heightAboveWaterlineMeters,
                                    double localSignificantWaveHeightMeters, double shoreWetnessWeight,
                                    SurfaceOpticalProperties* opticalPropertiesInOut) noexcept {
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
    const double verticalFade = 1.0 - smoothSurfaceRamp(heightAboveWaterlineMeters, 0.0, swashBandMeters);
    const double effectiveWetness = std::clamp(shoreWetnessWeight * verticalFade, 0.0, 1.0);
    dryRockAlbedoRgbInOut = evaluateLeknerDorfWetRockAlbedoRgb(dryRockAlbedoRgbInOut, effectiveWetness);
    if (opticalPropertiesInOut != nullptr) {
        applyCoastalSwashSurfaceOpticalProperties(*opticalPropertiesInOut, effectiveWetness);
    }
}

glm::vec3 evaluateSeaIceTopAlbedoRgb(double surfaceTemperatureKelvin) noexcept {
    const double coldSnowWeight =
        1.0 - smoothSurfaceRamp(surfaceTemperatureKelvin,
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
    const std::array<double, 4U> opticalExponents{
        -popeFryAbsorptionRedPerMeter * twoWayOpticalPath,
        -popeFryAbsorptionGreenPerMeter * twoWayOpticalPath,
        -popeFryAbsorptionBluePerMeter * twoWayOpticalPath,
        -clampedDepth / 45.0,
    };
    std::array<double, 4U> opticalTransmittances{};
    fastMathematics::evaluateFastExponentialBatch(opticalExponents.data(), opticalTransmittances.data(),
                                                  opticalExponents.size());
    const glm::vec3 seabedTransmittance{
        static_cast<float>(opticalTransmittances[0U]),
        static_cast<float>(opticalTransmittances[1U]),
        static_cast<float>(opticalTransmittances[2U]),
    };

    // Smoothly transition subsurface water-column volume scatter across coastal shelf (0-200 m), continental slope &
    // mid-ocean ridge (200 m-2.5 km), abyssal plain (2.5-5 km), and hadal trench (5-9 km) while keeping exact
    // continuity at depth == 0.0 m and preserving Earth's physical ~0.06 open-ocean orbital Bond albedo.
    const float coastalToShelfBlend = static_cast<float>(1.0 - opticalTransmittances[3U]);
    const float shelfToRidgeBlend = static_cast<float>(smoothSurfaceRamp(clampedDepth, 120.0, 2'400.0));
    const float ridgeToAbyssBlend = static_cast<float>(smoothSurfaceRamp(clampedDepth, 2'200.0, 5'200.0));
    const float abyssToTrenchBlend = static_cast<float>(smoothSurfaceRamp(clampedDepth, 4'800.0, 9'000.0));
    glm::vec3 waterColumnScatter =
        glm::mix(shallowShelfSubsurfaceScatterRgb, continentalShelfSubsurfaceScatterRgb, coastalToShelfBlend);
    waterColumnScatter = glm::mix(waterColumnScatter, midOceanRidgeSubsurfaceScatterRgb, shelfToRidgeBlend);
    waterColumnScatter = glm::mix(waterColumnScatter, abyssalPlainSubsurfaceScatterRgb, ridgeToAbyssBlend);
    waterColumnScatter = glm::mix(waterColumnScatter, hadalTrenchSubsurfaceScatterRgb, abyssToTrenchBlend);
    const glm::vec3 waterReturn =
        submergedSeabedAlbedoRgb * seabedTransmittance + waterColumnScatter * (glm::vec3{1.0f} - seabedTransmittance);
    return glm::clamp(waterReturn, glm::vec3{0.0010f}, glm::vec3{0.95f});
}

glm::vec3 evaluateOrbitalWaterAndIceAlbedoRgb(const glm::vec3& seabedAlbedoRgb, double waterDepthMeters,
                                              double surfaceIceFraction, double surfaceTemperatureKelvin) noexcept {
    if (!(waterDepthMeters > 0.0) || !std::isfinite(waterDepthMeters)) {
        return seabedAlbedoRgb;
    }
    const double clampedDepth = std::min(waterDepthMeters, 1.0e4);
    const glm::vec3 subsurfaceWaterAlbedo = evaluatePopeFryWaterAlbedoRgb(seabedAlbedoRgb, clampedDepth);
    // Add hemisphere-averaged dielectric sky reflection scaled smoothly from zero at dry seabed (depth -> 0) so
    // orbital and flat-map views retain Earth's physical ~0.06 open-ocean Bond albedo without shoreline discontinuity.
    const float surfaceFresnelCoverage =
        static_cast<float>(1.0 - fastMathematics::evaluateFastExponential(-clampedDepth / 0.25));
    const glm::vec3 orbitalWaterAlbedo =
        glm::clamp(subsurfaceWaterAlbedo + orbitalFresnelSkyContributionRgb * surfaceFresnelCoverage,
                   glm::vec3{0.0015f}, glm::vec3{0.95f});
    const double clampedIceFraction =
        std::isfinite(surfaceIceFraction) ? std::clamp(surfaceIceFraction, 0.0, 1.0) : 0.0;
    if (!(clampedIceFraction > 0.0)) {
        return orbitalWaterAlbedo;
    }
    const glm::vec3 seaIceAlbedo = evaluateSeaIceTopAlbedoRgb(surfaceTemperatureKelvin);
    return glm::mix(orbitalWaterAlbedo, seaIceAlbedo, static_cast<float>(clampedIceFraction));
}

void resolveSeaIceFloeSurfaceAlbedoRgb(double surfaceTemperatureKelvin, double combinedIceTaper, double albedoWeightSum,
                                       double totalCascadeAlbedoWeight, double resolvedAlbedoFloePresence,
                                       double combinedEdgeMask, double meanRoughness, const glm::vec3& waterAlbedoRgb,
                                       glm::vec3& matteAlbedoRgbInOut,
                                       OceanAndSeaIceSurfaceDecomposition* decompositionOut,
                                       SurfaceOpticalProperties* opticalPropertiesInOut) noexcept {
    const glm::vec3 seaIceTopAlbedo = evaluateSeaIceTopAlbedoRgb(surfaceTemperatureKelvin);
    // Smoothly band-limit Voronoi floe albedo toward area-conserving localIceFraction across far LODs (zero pop).
    const double albedoVisibility =
        totalCascadeAlbedoWeight > 0.0 ? std::clamp(albedoWeightSum / totalCascadeAlbedoWeight, 0.0, 1.0) : 0.0;
    const double resolvedFloeBlend = std::clamp(resolvedAlbedoFloePresence, 0.0, 1.0) * combinedIceTaper;
    const float edgeHighlightWeight =
        static_cast<float>(std::clamp(combinedEdgeMask * 0.75 * combinedIceTaper, 0.0, 0.65));
    const float roughnessTone =
        static_cast<float>(std::clamp(1.0 + 0.08 * albedoVisibility * meanRoughness, 0.90, 1.08));
    const glm::vec3 floeSurfaceAlbedo =
        glm::mix(glm::clamp(seaIceTopAlbedo * roughnessTone, glm::vec3{0.05f}, glm::vec3{0.92f}),
                 fracturedIceEdgeAlbedoRgb, edgeHighlightWeight);
    if (decompositionOut != nullptr) {
        decompositionOut->seaIceBlendWeight = static_cast<float>(resolvedFloeBlend);
        decompositionOut->seaIceSurfaceAlbedoRgb = floeSurfaceAlbedo;
    }
    if (opticalPropertiesInOut != nullptr) {
        applySeaIceSurfaceOpticalProperties(*opticalPropertiesInOut, static_cast<float>(resolvedFloeBlend),
                                            surfaceTemperatureKelvin);
    }
    matteAlbedoRgbInOut = glm::mix(waterAlbedoRgb, floeSurfaceAlbedo, static_cast<float>(resolvedFloeBlend));
}

} // namespace derivean::engine::surfaceExplorer
