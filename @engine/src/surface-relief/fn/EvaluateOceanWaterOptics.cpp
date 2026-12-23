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
// Y ≈ 0.525) vs cold snow-covered consolidated pack ice (~0.62 Bond, Y ≈ 0.631).
constexpr glm::vec3 meltingSeaIceAlbedoRgb{0.44f, 0.54f, 0.62f};
constexpr glm::vec3 coldSnowSeaIceAlbedoRgb{0.58f, 0.64f, 0.70f};

} // namespace

glm::vec3 evaluateSeaIceTopAlbedoRgb(double surfaceTemperatureKelvin) noexcept {
    const double coldSnowWeight =
        1.0 - magmaCrustSmoothRamp(surfaceTemperatureKelvin,
                                   simulation::columnHydrosphere::seaIceColdSnowAlbedoTemperatureKelvin,
                                   simulation::columnHydrosphere::seaIceSeawaterFreezingPointKelvin);
    return glm::mix(meltingSeaIceAlbedoRgb, coldSnowSeaIceAlbedoRgb, static_cast<float>(coldSnowWeight));
}

glm::vec3 evaluatePopeFryWaterAlbedoRgb(const glm::vec3& seabedAlbedoRgb, double waterDepthMeters) noexcept {
    if (!(waterDepthMeters > 0.0) || !std::isfinite(waterDepthMeters)) {
        return seabedAlbedoRgb;
    }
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
        seabedAlbedoRgb * seabedTransmittance + waterColumnScatter * (glm::vec3{1.0f} - seabedTransmittance);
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

} // namespace derivean::engine::surfaceExplorer
