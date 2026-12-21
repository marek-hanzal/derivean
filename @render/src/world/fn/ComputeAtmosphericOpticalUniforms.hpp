#pragma once

#include "column-atmosphere/constant/ColumnAtmosphereConstants.hpp"
#include "column-atmosphere/schema/PlanetAtmosphereState.hpp"
#include "world/schema/AtmosphericOpticalUniforms.hpp"

#include <algorithm>
#include <cmath>
#include <glm/common.hpp>
#include <glm/vec3.hpp>

namespace derivean::render::world {

// Computes composition-driven atmospheric scattering, real condensate Mie optical depth, and multiple-scattering tint
// strictly from authoritative PlanetAtmosphereState partial pressures, gravity, molar mass, and condensate fractions
// (zero fabricated particulate aerosols for particle-free CO2/N2 gas).
// References: Sneep & Ubachs (2005) Table 2 (N2, CO2); Harvey, Gallagher & Levelt Sengers (1998) (H2O refractivity);
// Bruneton & Neyret (2008); Hillaire (2020) multi-scattering approximation (docs/credits.md).
[[nodiscard]] inline AtmosphericOpticalUniforms computeAtmosphericOpticalUniformsFromPlanet(
    const simulation::columnAtmosphere::PlanetAtmosphereState& atmosphere,
    double surfaceGravityMetersPerSecondSquared) noexcept {
    using namespace simulation::columnAtmosphere;
    AtmosphericOpticalUniforms uniforms{};
    const double totalPressure = atmosphere.surfacePressurePascals;
    if (!(totalPressure > 0.0)) {
        return uniforms;
    }

    const double gravity = std::max(surfaceGravityMetersPerSecondSquared, 0.1);
    const double pressureScale = totalPressure / standardAtmospherePascals;
    const double waterFraction = std::clamp(atmosphere.waterVaporPartialPressurePascals / totalPressure, 0.0, 1.0);
    const double carbonDioxideFraction =
        std::clamp(atmosphere.carbonDioxidePartialPressurePascals / totalPressure, 0.0, 1.0);
    const double nitrogenFraction = std::clamp(atmosphere.nitrogenPartialPressurePascals / totalPressure, 0.0, 1.0);
    const double silicateFraction =
        std::clamp(atmosphere.silicateVaporPartialPressurePascals / totalPressure, 0.0, 1.0);

    // Composition-weighted molecular Rayleigh scattering cross-section relative to N2 (Sneep & Ubachs 2005 Table 2 for
    // N2 = 1.00x and CO2 = 2.50x; Harvey et al. 1998 refractivity scaling for H2O = 0.72x; high-T polarizability
    // estimate 3.20x with +/-50% uncertainty for silicate vapor), scaled by column number density P / (mu * g).
    const double relativeCrossSection = nitrogenFraction * nitrogenRelativeRayleighCrossSection +
                                        carbonDioxideFraction * carbonDioxideRelativeRayleighCrossSection +
                                        waterFraction * waterVaporRelativeRayleighCrossSection +
                                        silicateFraction * silicateVaporRelativeRayleighCrossSection;
    const double columnNumberRatio =
        pressureScale * (earthReferenceSurfaceGravityMetersPerSecondSquared / gravity) *
        (earthReferenceAirMolarMassKilogramsPerMole / std::max(atmosphere.meanMolarMassKilogramsPerMole, 0.002));
    const double rayleighMultiplier = std::max(0.0, columnNumberRatio * relativeCrossSection);

    // Earth 1-bar reference vertical Rayleigh optical depths at RGB wavelengths (Bruneton & Neyret 2008).
    const glm::vec3 baseEarthRayleigh{0.04872f, 0.11340f, 0.27804f};
    const glm::vec3 rayleighOpticalDepth = baseEarthRayleigh * static_cast<float>(rayleighMultiplier);

    // Authoritative condensate Mie scattering ONLY when real condensable species are present (zero fabricated CO2/dry
    // particulate aerosols):
    // - Condensing H2O steam / clouds: neutral white cloud droplet scattering (g ~ 0.78)
    // - Condensing silicate rock vapor (> 2200 K): high-temperature mineral condensate droplets
    const double steamWeight = std::clamp(atmosphere.steamSaturationFraction, 0.0, 1.0);
    const double silicateCondensate = std::clamp(atmosphere.silicateCondensateFraction, 0.0, 1.0);
    const double steamMieScale = 0.55 * steamWeight * std::min(1.0, pressureScale * 0.5);
    const double silicateMieScale = 1.40 * silicateCondensate;
    const double totalMieScalar = steamMieScale + silicateMieScale;

    const glm::vec3 neutralCloudSpectrum{0.96f, 1.00f, 1.04f};
    const glm::vec3 silicateCondensateSpectrum{0.78f, 1.00f, 1.55f};
    const float silicateSpectrumBlend =
        totalMieScalar > 0.0 ? static_cast<float>(std::clamp(silicateMieScale / totalMieScalar, 0.0, 1.0)) : 0.0f;
    const glm::vec3 mieOpticalDepth =
        glm::mix(neutralCloudSpectrum, silicateCondensateSpectrum, silicateSpectrumBlend) *
        static_cast<float>(totalMieScalar);

    const float mieAsymmetry = static_cast<float>(std::clamp(0.78 - 0.14 * silicateSpectrumBlend, 0.60, 0.80));

    // Abiotic particle-free N2/CO2/H2O atmospheres carry zero O3 or fabricated UV-absorbing aerosols; only genuine
    // condensing silicate mineral droplets introduce short-wavelength mineral absorption.
    const glm::vec3 condensateAbsorption =
        glm::vec3{0.015f, 0.055f, 0.19f} * static_cast<float>(0.85 * silicateCondensate);

    // Physical multiple-scattering optical weight and conservative-scattering color (Hillaire 2020):
    // - Optically thin pure gas (tau << 1): Rayleigh blue multiple-scattering fill
    // - Optically thick conservative Rayleigh gas or H2O steam clouds (tau_R,red >> 1): approaches neutral white
    // - Condensing high-temperature silicate vapor (> 2200 K): warm mineral-tinted condensate scatter
    const glm::vec3 totalVerticalExtinction = rayleighOpticalDepth + mieOpticalDepth + condensateAbsorption;
    const double meanVerticalOpticalDepth =
        (static_cast<double>(totalVerticalExtinction.x) + static_cast<double>(totalVerticalExtinction.y) +
         static_cast<double>(totalVerticalExtinction.z)) /
        3.0;
    const double multiScatterWeight = std::clamp(1.0 - std::exp(-meanVerticalOpticalDepth / 1.6), 0.0, 1.0);

    const glm::vec3 thinRayleighBlueTint{0.46f, 0.68f, 1.00f};
    const glm::vec3 opticallyThickWhiteTint{0.96f, 0.96f, 0.95f};
    const glm::vec3 silicateCondensateTint{1.00f, 0.56f, 0.30f};
    const float conservativeWhitening =
        static_cast<float>(std::clamp(1.0 - std::exp(-static_cast<double>(rayleighOpticalDepth.x) / 1.2), 0.0, 1.0));
    const float whiteCloudBlend = static_cast<float>(
        std::clamp(std::max(static_cast<double>(conservativeWhitening), 0.70 * steamWeight), 0.0, 1.0));
    glm::vec3 multiScatterTint = glm::mix(thinRayleighBlueTint, opticallyThickWhiteTint, whiteCloudBlend);
    multiScatterTint = glm::mix(multiScatterTint, silicateCondensateTint,
                                static_cast<float>(std::clamp(0.90 * silicateCondensate, 0.0, 0.92)));

    // Exact Beer-Lambert direct solar beam transmittance exp(-tau_mean) (zero artificial transmission floor) paired
    // with diffuse multiple-scattered sky-dome irradiance for optically thick atmospheres.
    const double skyIrradianceBoost =
        std::clamp(0.08 * std::min(pressureScale, 1.0) + 0.56 * multiScatterWeight, 0.0, 0.64);
    const double surfaceDirectSunTransmittance = std::clamp(std::exp(-meanVerticalOpticalDepth), 0.0, 1.0);

    uniforms.rayleighOpticalDepthAndMieAsymmetry = glm::vec4{rayleighOpticalDepth, mieAsymmetry};
    uniforms.mieOpticalDepthAndMultiScatterWeight = glm::vec4{mieOpticalDepth, static_cast<float>(multiScatterWeight)};
    uniforms.absorptionOpticalDepthAndSkyIrradianceBoost =
        glm::vec4{condensateAbsorption, static_cast<float>(skyIrradianceBoost)};
    uniforms.multiScatterTintAndSurfaceSunTransmittance =
        glm::vec4{multiScatterTint, static_cast<float>(surfaceDirectSunTransmittance)};
    return uniforms;
}

// Ensures any caller specifying surfaceAtmosphericPressureScale > 0 without explicit composition optics gets clean
// Earth-reference Rayleigh optical depths, while airless pressureScale <= 0 always resolves strictly to zero.
[[nodiscard]] inline AtmosphericOpticalUniforms resolveAtmosphericOpticalUniforms(
    float surfaceAtmosphericPressureScale, const AtmosphericOpticalUniforms& supplied) noexcept {
    if (!(surfaceAtmosphericPressureScale > 0.0f)) {
        return AtmosphericOpticalUniforms{};
    }
    const bool hasExplicitOptics =
        (supplied.rayleighOpticalDepthAndMieAsymmetry.x + supplied.rayleighOpticalDepthAndMieAsymmetry.y +
         supplied.rayleighOpticalDepthAndMieAsymmetry.z + supplied.mieOpticalDepthAndMultiScatterWeight.x +
         supplied.mieOpticalDepthAndMultiScatterWeight.y + supplied.mieOpticalDepthAndMultiScatterWeight.z) > 1.0e-7f;
    if (hasExplicitOptics) {
        return supplied;
    }
    const float pressure = surfaceAtmosphericPressureScale;
    const glm::vec3 rayleigh = glm::vec3{0.04872f, 0.11340f, 0.27804f} * pressure;
    const float meanOpticalDepth = (rayleigh.x + rayleigh.y + rayleigh.z) / 3.0f;
    const float multiScatter = std::clamp(1.0f - std::exp(-meanOpticalDepth / 1.6f), 0.0f, 1.0f);
    const float conservativeWhitening = std::clamp(1.0f - std::exp(-rayleigh.x / 1.2f), 0.0f, 1.0f);
    const glm::vec3 multiScatterTint =
        glm::mix(glm::vec3{0.46f, 0.68f, 1.00f}, glm::vec3{0.96f, 0.96f, 0.95f}, conservativeWhitening);
    return AtmosphericOpticalUniforms{
        .rayleighOpticalDepthAndMieAsymmetry = {rayleigh, 0.78f},
        .mieOpticalDepthAndMultiScatterWeight = {0.0f, 0.0f, 0.0f, multiScatter},
        .absorptionOpticalDepthAndSkyIrradianceBoost =
            {0.0f, 0.0f, 0.0f, std::clamp(0.08f * std::min(pressure, 1.0f) + 0.56f * multiScatter, 0.0f, 0.64f)},
        .multiScatterTintAndSurfaceSunTransmittance = {multiScatterTint,
                                                       std::clamp(std::exp(-meanOpticalDepth), 0.0f, 1.0f)},
    };
}

} // namespace derivean::render::world
