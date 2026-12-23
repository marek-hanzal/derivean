#pragma once

#include "lunar-orbit/constant/LunarOrbitReference.hpp"
#include "space-sky/schema/SpaceSkyLayout.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <glm/vec4.hpp>
#include <numbers>

namespace derivean::render::world {

// Computes local Moon unit direction (east, up, south) and dark-adapted lunar irradiance scale from the
// authoritative SpaceSkyLayout using Russell (1916) Lambertian sphere phase law, Kieffer & Stone (2005)
// visual geometric albedo (0.12), inverse-square lunar orbital distance, and lunar eclipse attenuation.
[[nodiscard]] inline glm::vec4 evaluateLocalLunarDirectionAndIrradiance(
    const SpaceSkyLayout& skyLayout, const engine::surfaceExplorer::SurfaceExplorer& explorer) noexcept {
    const glm::dvec3 worldMoonRaw{
        static_cast<double>(skyLayout.moonDirectionAndAngularRadius.x),
        static_cast<double>(skyLayout.moonDirectionAndAngularRadius.y),
        static_cast<double>(skyLayout.moonDirectionAndAngularRadius.z),
    };
    const double moonDirectionLength = glm::length(worldMoonRaw);
    const double moonDistanceMeters = static_cast<double>(skyLayout.moonPrimeMeridianDirectionAndDistanceMeters.w);
    const double moonSolarScale = static_cast<double>(skyLayout.moonSunwardDirectionAndIrradianceScale.w);
    if (!(moonDirectionLength > 1.0e-6) || !(moonDistanceMeters > simulation::astronomy::lunarMeanRadiusMeters) ||
        !(moonSolarScale > 0.0)) {
        return glm::vec4{0.0f, 0.0f, 0.0f, 0.0f};
    }

    const glm::dvec3 worldMoonUnit = worldMoonRaw / moonDirectionLength;
    const glm::dvec3 worldMoonSunwardRaw{
        static_cast<double>(skyLayout.moonSunwardDirectionAndIrradianceScale.x),
        static_cast<double>(skyLayout.moonSunwardDirectionAndIrradianceScale.y),
        static_cast<double>(skyLayout.moonSunwardDirectionAndIrradianceScale.z),
    };
    const double sunwardLength = glm::length(worldMoonSunwardRaw);
    const glm::dvec3 worldMoonSunwardUnit =
        sunwardLength > 1.0e-6 ? (worldMoonSunwardRaw / sunwardLength) : -worldMoonUnit;

    // Phase angle alpha = 0 at full Moon (sunward direction equals -worldMoonUnit), pi at new Moon.
    const double phaseCosine = std::clamp(-glm::dot(worldMoonUnit, worldMoonSunwardUnit), -1.0, 1.0);
    const double phaseAngleRadians = std::acos(phaseCosine);
    const double lambertianPhaseIntegral = std::max(
        0.0, (std::sin(phaseAngleRadians) + (std::numbers::pi - phaseAngleRadians) * phaseCosine) / std::numbers::pi);
    if (!(lambertianPhaseIntegral > 1.0e-6)) {
        return glm::vec4{0.0f, 0.0f, 0.0f, 0.0f};
    }

    constexpr double lunarVisualGeometricAlbedo = 0.12;
    constexpr double modernFullMoonPhysicalSolarRatio = 2.45e-6;
    constexpr double modernFullMoonDisplayIrradiance = 0.048;
    constexpr double maximumLunarDisplayIrradiance = 0.42;

    const double radiusOverDistance = simulation::astronomy::lunarMeanRadiusMeters / moonDistanceMeters;
    const double eclipseAttenuation = skyLayout.solarDiscAndEclipseModes.z > 0.5f ? 0.02 : 1.0;
    const double fullMoonPhysicalSolarRatio =
        lunarVisualGeometricAlbedo * radiusOverDistance * radiusOverDistance * moonSolarScale;
    // Apply square-root mesopic dark adaptation strictly to the orbital distance and solar-scale full-Moon flux ratio
    // so modern 60.3 R_Earth (~0.048 soft silver moonlight) and close Hadean 4.5 R_Earth (<= 0.42 bright lunar
    // twilight) stay well-exposed, while phase integral and eclipse attenuation remain strictly linear (a 5% crescent
    // is ~5% as bright as full Moon, and a total lunar eclipse is ~2% as bright).
    const double fullMoonDisplayIrradiance = std::min(
        maximumLunarDisplayIrradiance,
        modernFullMoonDisplayIrradiance * std::sqrt(fullMoonPhysicalSolarRatio / modernFullMoonPhysicalSolarRatio));
    const double lunarDisplayIrradiance = fullMoonDisplayIrradiance * lambertianPhaseIntegral * eclipseAttenuation;

    const glm::dvec3 localMoon{
        glm::dot(worldMoonUnit, explorer.east),
        glm::dot(worldMoonUnit, explorer.up),
        glm::dot(worldMoonUnit, explorer.south),
    };
    return glm::vec4{
        static_cast<float>(localMoon.x),
        static_cast<float>(localMoon.y),
        static_cast<float>(localMoon.z),
        static_cast<float>(lunarDisplayIrradiance),
    };
}

} // namespace derivean::render::world
