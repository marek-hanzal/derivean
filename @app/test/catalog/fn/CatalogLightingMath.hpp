#pragma once

#include "schema/CatalogLightingState.hpp"

#include <algorithm>
#include <cmath>
#include <glm/common.hpp>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <numbers>

namespace derivean::application::catalog {

struct CatalogStudioLightingRig {
    glm::vec3 sunDirectionUnit{0.55f, 0.60f, 0.58f};
    float sunElevationSine = 0.60f;
    glm::vec3 sunIrradianceOverPi{1.15f, 1.12f, 1.06f};
    glm::vec3 skyZenithIrradiance{0.24f, 0.32f, 0.46f};
    glm::vec3 skyHorizonIrradiance{0.34f, 0.37f, 0.42f};
    glm::vec3 groundBounceIrradiance{0.11f, 0.10f, 0.09f};
};

inline void applyCatalogLightingPreset(CatalogLightingState& lighting, CatalogLightingPreset preset) noexcept {
    lighting.activePreset = preset;
    switch (preset) {
    case CatalogLightingPreset::Noon:
        lighting.sunAzimuthDegrees = 35.0f;
        lighting.sunElevationDegrees = 68.0f;
        break;
    case CatalogLightingPreset::GoldenHour:
        lighting.sunAzimuthDegrees = 58.0f;
        lighting.sunElevationDegrees = 14.0f;
        break;
    case CatalogLightingPreset::Backlight:
        lighting.sunAzimuthDegrees = 212.0f;
        lighting.sunElevationDegrees = 22.0f;
        break;
    case CatalogLightingPreset::Custom:
        break;
    }
}

[[nodiscard]] inline CatalogStudioLightingRig evaluateCatalogStudioLightingRig(
    const CatalogLightingState& lighting) noexcept {
    constexpr float degreesToRadians = std::numbers::pi_v<float> / 180.0f;
    const float azimuthRadians = lighting.sunAzimuthDegrees * degreesToRadians;
    const float elevationRadians = std::clamp(lighting.sunElevationDegrees, 4.0f, 88.0f) * degreesToRadians;
    const float cosineElevation = std::cos(elevationRadians);
    const float sineElevation = std::sin(elevationRadians);
    const glm::vec3 sunDirectionUnit = glm::normalize(glm::vec3{
        cosineElevation * std::sin(azimuthRadians),
        sineElevation,
        cosineElevation * std::cos(azimuthRadians),
    });

    // Smooth elevation-driven solar color temperature matching DeRivean outdoor Beer-Lambert radiometry
    // (referenceSolarIrradianceOverPi = 1.15 in world/AtmosphericOpticalUniforms.slang).
    const float highSunFactor = std::clamp((sineElevation - 0.12f) / 0.56f, 0.0f, 1.0f);
    const float goldenBlend = 1.0f - highSunFactor * highSunFactor * (3.0f - 2.0f * highSunFactor);
    const glm::vec3 noonSunTint{1.00f, 0.985f, 0.955f};
    const glm::vec3 goldenSunTint{1.08f, 0.68f, 0.36f};
    const glm::vec3 sunColor = glm::mix(noonSunTint, goldenSunTint, goldenBlend);
    const float solarScale = glm::mix(1.20f, 1.02f, goldenBlend);

    const glm::vec3 noonZenith{0.20f, 0.29f, 0.44f};
    const glm::vec3 goldenZenith{0.13f, 0.19f, 0.33f};
    const glm::vec3 noonHorizon{0.34f, 0.38f, 0.43f};
    const glm::vec3 goldenHorizon{0.44f, 0.28f, 0.19f};
    const glm::vec3 noonGroundBounce{0.12f, 0.115f, 0.105f};
    const glm::vec3 goldenGroundBounce{0.11f, 0.085f, 0.068f};

    return CatalogStudioLightingRig{
        .sunDirectionUnit = sunDirectionUnit,
        .sunElevationSine = sineElevation,
        .sunIrradianceOverPi = sunColor * solarScale,
        .skyZenithIrradiance = glm::mix(noonZenith, goldenZenith, goldenBlend),
        .skyHorizonIrradiance = glm::mix(noonHorizon, goldenHorizon, goldenBlend),
        .groundBounceIrradiance = glm::mix(noonGroundBounce, goldenGroundBounce, goldenBlend),
    };
}

} // namespace derivean::application::catalog
