#pragma once

#include "lunar-orbit/constant/LunarOrbitReference.hpp"
#include "math/fn/Smoothstep.hpp"
#include "space-sky/schema/SpaceSkyLayout.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <glm/vec4.hpp>
#include <numbers>

namespace derivean::render::world {

struct LocalLunarIlluminationState {
    glm::vec4 directionAndIrradianceScale{0.0f, 0.0f, 0.0f, 0.0f};
    float solarDiscVisibilityFraction = 1.0f;
    float eclipseUmbraDepth = 0.0f;
};

namespace detail {

[[nodiscard]] inline double evaluateCircularSegmentArea(double radius, double chordOffset) noexcept {
    const double cosineHalfAngle = std::clamp(chordOffset / radius, -1.0, 1.0);
    const double halfAngle = std::acos(cosineHalfAngle);
    return radius * radius * (halfAngle - std::sin(halfAngle) * cosineHalfAngle);
}

} // namespace detail

// Evaluates the continuous unoccluded solar-disc visibility fraction [0.0, 1.0] at the Moon's center from
// SpaceSkyLayout.eclipseGeometry, matching EvaluateSpaceSky.slang / SolarDiscVisibility.slang across penumbral,
// partial, and total lunar eclipses with zero binary cliff on penumbral graze.
[[nodiscard]] inline double evaluateLunarSolarDiscVisibilityFraction(const SpaceSkyLayout& skyLayout) noexcept {
    if (skyLayout.solarDiscAndEclipseModes.z <= 0.5f) {
        return 1.0;
    }
    const double sunRadiusInPlanetRadii = static_cast<double>(skyLayout.eclipseGeometry.sunCenterAndRadius.w);
    if (!(sunRadiusInPlanetRadii > 0.0)) {
        return 0.0;
    }
    const glm::dvec3 sunCenterInPlanetRadii{
        static_cast<double>(skyLayout.eclipseGeometry.sunCenterAndRadius.x),
        static_cast<double>(skyLayout.eclipseGeometry.sunCenterAndRadius.y),
        static_cast<double>(skyLayout.eclipseGeometry.sunCenterAndRadius.z),
    };
    const glm::dvec3 moonCenterInPlanetRadii{
        static_cast<double>(skyLayout.eclipseGeometry.moonCenterAndRadius.x),
        static_cast<double>(skyLayout.eclipseGeometry.moonCenterAndRadius.y),
        static_cast<double>(skyLayout.eclipseGeometry.moonCenterAndRadius.z),
    };
    const glm::dvec3 vectorToSun = sunCenterInPlanetRadii - moonCenterInPlanetRadii;
    const glm::dvec3 vectorToPlanet = -moonCenterInPlanetRadii;
    const double sunDistance = glm::length(vectorToSun);
    const double planetDistance = glm::length(vectorToPlanet);
    if (!(sunDistance > sunRadiusInPlanetRadii) || !(planetDistance > 1.0)) {
        return 0.0;
    }
    if (planetDistance >= sunDistance || glm::dot(vectorToSun, vectorToPlanet) <= 0.0) {
        return 1.0;
    }

    const glm::dvec3 solarDirectionUnit = vectorToSun / sunDistance;
    const glm::dvec3 planetDirectionUnit = vectorToPlanet / planetDistance;
    const double solarAngularRadiusRadians = std::asin(std::clamp(sunRadiusInPlanetRadii / sunDistance, 0.0, 1.0));
    const double planetAngularRadiusRadians = std::asin(std::clamp(1.0 / planetDistance, 0.0, 1.0));
    const double separationRadians = std::atan2(glm::length(glm::cross(solarDirectionUnit, planetDirectionUnit)),
                                                glm::dot(solarDirectionUnit, planetDirectionUnit));
    if (separationRadians >= solarAngularRadiusRadians + planetAngularRadiusRadians) {
        return 1.0;
    }
    if (planetAngularRadiusRadians >= separationRadians + solarAngularRadiusRadians) {
        return 0.0;
    }
    const double scaledPlanetRadius = planetAngularRadiusRadians / solarAngularRadiusRadians;
    if (solarAngularRadiusRadians >= separationRadians + planetAngularRadiusRadians) {
        return std::clamp(1.0 - scaledPlanetRadius * scaledPlanetRadius, 0.0, 1.0);
    }
    const double scaledSeparation = separationRadians / solarAngularRadiusRadians;
    const double solarChordOffset =
        0.5 * (scaledSeparation + (1.0 - scaledPlanetRadius * scaledPlanetRadius) / scaledSeparation);
    const double overlapArea =
        detail::evaluateCircularSegmentArea(1.0, solarChordOffset) +
        detail::evaluateCircularSegmentArea(scaledPlanetRadius, scaledSeparation - solarChordOffset);
    return std::clamp(1.0 - overlapArea / std::numbers::pi, 0.0, 1.0);
}

// Computes local Moon unit direction (east, up, south), dark-adapted lunar irradiance scale, continuous solar-disc
// visibility at Moon center, and umbral redness depth from SpaceSkyLayout using Russell (1916) Lambertian phase law,
// Kieffer & Stone (2005) visual geometric albedo (0.12), inverse-square lunar orbital distance, and atmosphere-aware
// continuous lunar eclipse attenuation (2% coppery-red refracted umbra on atmospheric worlds, 0% on airless worlds).
[[nodiscard]] inline LocalLunarIlluminationState evaluateLocalLunarIllumination(
    const SpaceSkyLayout& skyLayout, const engine::surfaceExplorer::SurfaceExplorer& explorer,
    double atmospherePressureScale = 1.0) noexcept {
    LocalLunarIlluminationState state{};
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
        return state;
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
        return state;
    }

    constexpr double lunarVisualGeometricAlbedo = 0.12;
    constexpr double modernFullMoonPhysicalSolarRatio = 2.45e-6;
    constexpr double modernFullMoonDisplayIrradiance = 0.048;
    constexpr double maximumLunarDisplayIrradiance = 0.42;
    constexpr double terrestrialUmbraRefractionFloor = 0.02;

    const double lunarSolarVisibility = evaluateLunarSolarDiscVisibilityFraction(skyLayout);
    const double safePressureScale =
        std::isfinite(atmospherePressureScale) ? std::max(0.0, atmospherePressureScale) : 0.0;
    const double atmosphericPresence = simulation::math::evaluateSmoothStep(0.0, 0.25, safePressureScale);
    const double umbralFloor = terrestrialUmbraRefractionFloor * atmosphericPresence;
    const double effectiveEclipseScale = umbralFloor + (1.0 - umbralFloor) * lunarSolarVisibility;
    const double atmosphericUmbraWeight = terrestrialUmbraRefractionFloor * (1.0 - lunarSolarVisibility);
    const double totalAtmosphericFluxWeight = lunarSolarVisibility + atmosphericUmbraWeight;
    const double eclipseUmbraDepth = (lunarSolarVisibility < 1.0 && totalAtmosphericFluxWeight > 1.0e-12)
                                         ? std::clamp(atmosphericUmbraWeight / totalAtmosphericFluxWeight, 0.0, 1.0)
                                         : 0.0;

    const double radiusOverDistance = simulation::astronomy::lunarMeanRadiusMeters / moonDistanceMeters;
    const double fullMoonPhysicalSolarRatio =
        lunarVisualGeometricAlbedo * radiusOverDistance * radiusOverDistance * moonSolarScale;
    const double fullMoonDisplayIrradiance = std::min(
        maximumLunarDisplayIrradiance,
        modernFullMoonDisplayIrradiance * std::sqrt(fullMoonPhysicalSolarRatio / modernFullMoonPhysicalSolarRatio));
    const double lunarDisplayIrradiance = fullMoonDisplayIrradiance * lambertianPhaseIntegral * effectiveEclipseScale;

    const glm::dvec3 localMoon{
        glm::dot(worldMoonUnit, explorer.east),
        glm::dot(worldMoonUnit, explorer.up),
        glm::dot(worldMoonUnit, explorer.south),
    };
    state.directionAndIrradianceScale = glm::vec4{
        static_cast<float>(localMoon.x),
        static_cast<float>(localMoon.y),
        static_cast<float>(localMoon.z),
        static_cast<float>(lunarDisplayIrradiance),
    };
    state.solarDiscVisibilityFraction = static_cast<float>(lunarSolarVisibility);
    state.eclipseUmbraDepth = static_cast<float>(eclipseUmbraDepth);
    return state;
}

[[nodiscard]] inline glm::vec4 evaluateLocalLunarDirectionAndIrradiance(
    const SpaceSkyLayout& skyLayout, const engine::surfaceExplorer::SurfaceExplorer& explorer,
    double atmospherePressureScale = 1.0) noexcept {
    return evaluateLocalLunarIllumination(skyLayout, explorer, atmospherePressureScale).directionAndIrradianceScale;
}

} // namespace derivean::render::world
