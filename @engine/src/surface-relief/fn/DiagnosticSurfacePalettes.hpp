#pragma once

#include "branchless-math/fn/CompilerAssumptions.hpp"
#include "surface-relief/fn/BuildDiagnosticSurfaceMapLayers.hpp"
#include "surface-relief/fn/ClimateLithologyDiagnosticPalettes.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <glm/common.hpp>
#include <span>

namespace derivean::engine::surfaceExplorer::detail {

inline constexpr std::array<glm::vec3, 5U> thermalPaletteStops{{
    {0.07f, 0.09f, 0.22f},
    {0.34f, 0.14f, 0.42f},
    {0.76f, 0.24f, 0.24f},
    {0.96f, 0.56f, 0.16f},
    {0.99f, 0.94f, 0.64f},
}};

inline constexpr std::array<glm::vec3, 5U> mineralPaletteStops{{
    {0.18f, 0.22f, 0.28f},
    {0.31f, 0.40f, 0.47f},
    {0.56f, 0.58f, 0.52f},
    {0.78f, 0.66f, 0.44f},
    {0.92f, 0.85f, 0.68f},
}};

inline constexpr std::array<glm::vec3, 5U> pressurePaletteStops{{
    {0.08f, 0.16f, 0.29f},
    {0.14f, 0.37f, 0.56f},
    {0.25f, 0.62f, 0.65f},
    {0.62f, 0.81f, 0.56f},
    {0.96f, 0.93f, 0.62f},
}};

inline constexpr std::array<glm::vec3, 5U> liquidPaletteStops{{
    {0.12f, 0.15f, 0.20f},
    {0.38f, 0.19f, 0.16f},
    {0.74f, 0.26f, 0.12f},
    {0.95f, 0.52f, 0.14f},
    {0.99f, 0.89f, 0.48f},
}};

// Pure dry topographic hypsometric elevation ramp (zero fake blue on dry sub-zero basins): deep abyssal basalt-charcoal
// -> dark umber lowlands -> muted olive-stone midlands -> warm ochre highlands -> crisp pale granite/ivory peaks.
inline constexpr std::array<glm::vec3, 6U> hypsometricElevationStops{{
    {0.10f, 0.10f, 0.12f},
    {0.25f, 0.21f, 0.18f},
    {0.44f, 0.42f, 0.31f},
    {0.68f, 0.54f, 0.33f},
    {0.84f, 0.75f, 0.62f},
    {0.96f, 0.94f, 0.89f},
}};

// Dark-background luminous cyan-amber-gold palette so active faults and shear zones glow sharply against rigid crust.
inline constexpr std::array<glm::vec3, 5U> strainAndDamageStops{{
    {0.04f, 0.05f, 0.09f},
    {0.07f, 0.24f, 0.41f},
    {0.14f, 0.64f, 0.68f},
    {0.96f, 0.52f, 0.14f},
    {1.00f, 0.96f, 0.72f},
}};

// Primary mafic basaltic crust thickness palette: dark abyssal slate -> deep oceanic steel -> basaltic bronze -> ochre.
inline constexpr std::array<glm::vec3, 5U> basaltCrustPaletteStops{{
    {0.06f, 0.08f, 0.12f},
    {0.13f, 0.22f, 0.34f},
    {0.23f, 0.42f, 0.50f},
    {0.64f, 0.52f, 0.32f},
    {0.94f, 0.80f, 0.52f},
}};

// Differentiated felsic continental crust palette: dark oceanic charcoal -> dusty terracotta -> warm granite -> ivory.
inline constexpr std::array<glm::vec3, 5U> felsicCrustPaletteStops{{
    {0.06f, 0.07f, 0.11f},
    {0.34f, 0.22f, 0.26f},
    {0.68f, 0.41f, 0.34f},
    {0.89f, 0.69f, 0.52f},
    {0.98f, 0.94f, 0.85f},
}};

// Thermal lithosphere thickness palette: dark zero base -> warm thin spreading ridge -> cool mature plate -> thick ice.
inline constexpr std::array<glm::vec3, 5U> lithosphereThicknessPaletteStops{{
    {0.07f, 0.06f, 0.08f},
    {0.52f, 0.22f, 0.18f},
    {0.20f, 0.52f, 0.62f},
    {0.38f, 0.74f, 0.88f},
    {0.88f, 0.96f, 0.99f},
}};

// Depleted harzburgite cratonic keel palette: dark neutral slate -> deep olivine -> emerald-jade -> bright chartreuse.
inline constexpr std::array<glm::vec3, 5U> cratonicKeelPaletteStops{{
    {0.06f, 0.08f, 0.11f},
    {0.11f, 0.28f, 0.22f},
    {0.19f, 0.54f, 0.36f},
    {0.54f, 0.79f, 0.38f},
    {0.90f, 0.96f, 0.62f},
}};

// Subducting slab negative-buoyancy trench palette: dark slate -> deep violet -> luminous magenta -> bright lavender.
inline constexpr std::array<glm::vec3, 5U> slabPullPaletteStops{{
    {0.05f, 0.06f, 0.10f},
    {0.24f, 0.13f, 0.42f},
    {0.58f, 0.20f, 0.66f},
    {0.90f, 0.42f, 0.74f},
    {0.99f, 0.86f, 0.95f},
}};

// Authoritative liquid water depth palette (Pope & Fry 1997): neutral dry charcoal at exact 0 m -> luminous coastal
// shallow turquoise -> shelf cerulean -> deep cobalt -> abyssal sapphire-navy.
inline constexpr std::array<glm::vec3, 5U> waterDepthPaletteStops{{
    {0.08f, 0.08f, 0.10f},
    {0.16f, 0.66f, 0.72f},
    {0.10f, 0.46f, 0.68f},
    {0.06f, 0.25f, 0.54f},
    {0.03f, 0.10f, 0.28f},
}};

// Authoritative cryospheric sea-ice cover palette: dark ice-free slate at exact 0% -> glacial steel -> frost cyan ->
// crisp snow-covered polar pack white at 100%.
inline constexpr std::array<glm::vec3, 5U> seaIcePaletteStops{{
    {0.06f, 0.08f, 0.12f},
    {0.16f, 0.34f, 0.52f},
    {0.36f, 0.64f, 0.80f},
    {0.70f, 0.86f, 0.94f},
    {0.95f, 0.98f, 1.00f},
}};

[[nodiscard]] inline std::span<const glm::vec3> selectPaletteStops(ScalarDiagnosticPalette palette) noexcept {
    switch (palette) {
    case ScalarDiagnosticPalette::Thermal:
        return thermalPaletteStops;
    case ScalarDiagnosticPalette::Mineral:
        return mineralPaletteStops;
    case ScalarDiagnosticPalette::Pressure:
        return pressurePaletteStops;
    case ScalarDiagnosticPalette::Liquid:
        return liquidPaletteStops;
    case ScalarDiagnosticPalette::HypsometricElevation:
        return hypsometricElevationStops;
    case ScalarDiagnosticPalette::StrainAndDamage:
        return strainAndDamageStops;
    case ScalarDiagnosticPalette::BasaltCrust:
        return basaltCrustPaletteStops;
    case ScalarDiagnosticPalette::FelsicCrust:
        return felsicCrustPaletteStops;
    case ScalarDiagnosticPalette::LithosphereThickness:
        return lithosphereThicknessPaletteStops;
    case ScalarDiagnosticPalette::CratonicKeel:
        return cratonicKeelPaletteStops;
    case ScalarDiagnosticPalette::SlabPull:
        return slabPullPaletteStops;
    case ScalarDiagnosticPalette::WaterDepth:
        return waterDepthPaletteStops;
    case ScalarDiagnosticPalette::SeaIce:
        return seaIcePaletteStops;
    case ScalarDiagnosticPalette::Precipitation:
        return precipitationPaletteStops;
    case ScalarDiagnosticPalette::Aridity:
        return aridityPaletteStops;
    case ScalarDiagnosticPalette::SedimentCover:
        return sedimentCoverPaletteStops;
    case ScalarDiagnosticPalette::VolcanicEdifices:
        return volcanicEdificesPaletteStops;
    case ScalarDiagnosticPalette::GlacialErosion:
        return glacialErosionPaletteStops;
    case ScalarDiagnosticPalette::SoilThickness:
        return soilThicknessPaletteStops;
    case ScalarDiagnosticPalette::VegetationBiomass:
        return vegetationBiomassPaletteStops;
    case ScalarDiagnosticPalette::BiogenicCarbonate:
        return biogenicCarbonatePaletteStops;
    }
    branchlessMath::markUnreachable();
}

[[nodiscard]] inline glm::vec3 sampleColorStops(std::span<const glm::vec3> stops, double fraction) noexcept {
    const float clamped = static_cast<float>(std::clamp(fraction, 0.0, 1.0));
    const float scaled = clamped * static_cast<float>(stops.size() - 1U);
    const auto lowerIndex = static_cast<std::size_t>(std::min<float>(scaled, static_cast<float>(stops.size() - 2U)));
    const float localFraction = scaled - static_cast<float>(lowerIndex);
    return glm::mix(stops[lowerIndex], stops[lowerIndex + 1U], localFraction);
}

inline void fillLegendSwatchesFromStops(std::span<const glm::vec3> stops,
                                        std::array<glm::vec3, diagnosticLegendSwatchCount>& swatchesOut) noexcept {
    for (std::size_t swatchIndex = 0U; swatchIndex < diagnosticLegendSwatchCount; ++swatchIndex) {
        const double fraction =
            static_cast<double>(swatchIndex) / static_cast<double>(diagnosticLegendSwatchCount - 1U);
        swatchesOut[swatchIndex] = sampleColorStops(stops, fraction);
    }
}

[[nodiscard]] inline float encodeLinearToSrgbChannel(double linearValue) noexcept {
    const double clamped = std::clamp(linearValue, 0.0, 1.0);
    const double encoded = clamped <= 0.0031308 ? (12.92 * clamped) : (1.055 * std::pow(clamped, 1.0 / 2.4) - 0.055);
    return static_cast<float>(std::clamp(encoded, 0.0, 1.0));
}

// Perceptually uniform cyclic azimuth hue via Ottosson (2020) OKLab at constant lightness L = 0.74, chroma C = 0.125.
[[nodiscard]] inline glm::vec3 evaluateCyclicAzimuthSrgb(double azimuthRadians) noexcept {
    constexpr double perceptualLightness = 0.74;
    constexpr double perceptualChroma = 0.125;
    const double channelA = perceptualChroma * std::cos(azimuthRadians);
    const double channelB = perceptualChroma * std::sin(azimuthRadians);
    const double cubeRootL = perceptualLightness + 0.3963377774 * channelA + 0.2158037573 * channelB;
    const double cubeRootM = perceptualLightness - 0.1055613458 * channelA - 0.0638541728 * channelB;
    const double cubeRootS = perceptualLightness - 0.0894841775 * channelA - 1.2914855480 * channelB;
    const double coneL = cubeRootL * cubeRootL * cubeRootL;
    const double coneM = cubeRootM * cubeRootM * cubeRootM;
    const double coneS = cubeRootS * cubeRootS * cubeRootS;
    return glm::vec3{
        encodeLinearToSrgbChannel(4.0767416621 * coneL - 3.3077115913 * coneM + 0.2309699292 * coneS),
        encodeLinearToSrgbChannel(-1.2684380046 * coneL + 2.6097574011 * coneM - 0.3413193965 * coneS),
        encodeLinearToSrgbChannel(-0.0041960863 * coneL - 0.7034186147 * coneM + 1.7076147010 * coneS),
    };
}

} // namespace derivean::engine::surfaceExplorer::detail
