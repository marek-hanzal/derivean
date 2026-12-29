#pragma once

#include "planet-surface/schema/AtmosphereLookupUniforms.hpp"
#include "planet-surface/schema/PlanetSurfacePreparedFrame.hpp"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>

namespace derivean::render::world {

inline constexpr float minimumAerialFroxelDistanceMeters = 65536.0f;
inline constexpr float maximumAerialFroxelDistanceMeters = 262144.0f;
inline constexpr float horizonMarginDistanceMeters = 16000.0f;

// Computes the normalized 6-band CIE 1931 Rayleigh sunset afterglow chromaticity (airmass 26.0, matching
// SurfaceAtmosphericLighting.slang identically) once per atmosphere update instead of per fragment.
[[nodiscard]] inline glm::vec3 evaluateNormalizedSunsetAfterglowRgb(float rayleighOpticalDepth550) noexcept {
    constexpr glm::vec3 shortCrossSections{2.3727952f, 1.5419811f, 1.1121534f};
    constexpr glm::vec3 longCrossSections{0.8205599f, 0.6398260f, 0.5086232f};
    constexpr glm::vec3 redShortWeights{0.0679897f, -0.2586605f, -0.2140284f};
    constexpr glm::vec3 redLongWeights{0.5094248f, 0.7111956f, 0.1840788f};
    constexpr glm::vec3 greenShortWeights{-0.0834015f, 0.2540822f, 0.5685123f};
    constexpr glm::vec3 greenLongWeights{0.2922533f, -0.0171128f, -0.0143335f};
    constexpr glm::vec3 blueShortWeights{0.8712185f, 0.2426587f, -0.0529896f};
    constexpr glm::vec3 blueLongWeights{-0.0466504f, -0.0122978f, -0.0019394f};

    const float opticalDepthScale = 26.0f * std::max(rayleighOpticalDepth550, 0.0f);
    const glm::vec3 shortTransmittance{
        std::exp(-shortCrossSections.x * opticalDepthScale),
        std::exp(-shortCrossSections.y * opticalDepthScale),
        std::exp(-shortCrossSections.z * opticalDepthScale),
    };
    const glm::vec3 longTransmittance{
        std::exp(-longCrossSections.x * opticalDepthScale),
        std::exp(-longCrossSections.y * opticalDepthScale),
        std::exp(-longCrossSections.z * opticalDepthScale),
    };
    const glm::vec3 afterglowChromaticity{
        std::clamp(glm::dot(shortTransmittance, redShortWeights) + glm::dot(longTransmittance, redLongWeights), 0.0f,
                   1.0f),
        std::clamp(glm::dot(shortTransmittance, greenShortWeights) + glm::dot(longTransmittance, greenLongWeights),
                   0.0f, 1.0f),
        std::clamp(glm::dot(shortTransmittance, blueShortWeights) + glm::dot(longTransmittance, blueLongWeights), 0.0f,
                   1.0f),
    };
    const float peakChannel = std::max({afterglowChromaticity.x, afterglowChromaticity.y, afterglowChromaticity.z});
    return peakChannel > 1.0e-5f ? (afterglowChromaticity / peakChannel) : glm::vec3{1.0f, 0.55f, 0.25f};
}

[[nodiscard]] inline float resolveMaximumAerialFroxelDistanceMeters(
    const PlanetSurfaceUniforms& surfaceUniforms) noexcept {
    const float planetRadiusMeters = std::max(surfaceUniforms.eyeMetersAndRadius.w, 1.0f);
    const glm::vec3 observerFromCenter(surfaceUniforms.localObserverAndSolarRadiusRadians);
    const float observerAltitudeMeters = std::max(0.0f, glm::length(observerFromCenter) - planetRadiusMeters);
    const float geometricHorizonMeters = std::sqrt(std::max(0.0f, 2.0f * planetRadiusMeters * observerAltitudeMeters +
                                                                      observerAltitudeMeters * observerAltitudeMeters));
    const float maximumReliefMeters = std::clamp(surfaceUniforms.maximumPlanetaryReliefMeters, 0.0f, 32000.0f);
    const float reliefHorizonMeters = std::sqrt(
        std::max(0.0f, 2.0f * planetRadiusMeters * maximumReliefMeters + maximumReliefMeters * maximumReliefMeters));
    return std::clamp(geometricHorizonMeters + reliefHorizonMeters + horizonMarginDistanceMeters,
                      minimumAerialFroxelDistanceMeters, maximumAerialFroxelDistanceMeters);
}

[[nodiscard]] inline AerialPerspectiveFroxelBakeUniforms buildAerialPerspectiveFroxelBakeUniforms(
    const PlanetSurfacePreparedFrame& preparedFrame, float maximumDistanceMeters, bool bakeActive) noexcept {
    const PlanetSurfaceUniforms& surfaceUniforms = preparedFrame.surfaceUniforms;
    const PlanetSurfaceSkyUniforms& skyUniforms = preparedFrame.skyUniforms;

    const glm::vec3 rawLook(preparedFrame.explorerView.look);
    const glm::vec3 rawRight(preparedFrame.explorerView.right);
    const float lookLength = glm::length(rawLook);
    const float rightLength = glm::length(rawRight);
    const glm::vec3 localLookUnit = lookLength > 1.0e-5f ? (rawLook / lookLength) : glm::vec3{0.0f, 0.0f, -1.0f};
    const glm::vec3 localRightUnit = rightLength > 1.0e-5f ? (rawRight / rightLength) : glm::vec3{1.0f, 0.0f, 0.0f};
    const glm::vec3 rawUp = glm::cross(localRightUnit, localLookUnit);
    const float upLength = glm::length(rawUp);
    const glm::vec3 localUpUnit = upLength > 1.0e-5f ? (rawUp / upLength) : glm::vec3{0.0f, 1.0f, 0.0f};

    const float tangentHalfAngle = std::max(glm::length(glm::vec3(skyUniforms.worldUp)), 1.0e-4f);
    const float tangentHalfAngleTimesAspect = std::max(glm::length(glm::vec3(skyUniforms.worldRight)), 1.0e-4f);

    return AerialPerspectiveFroxelBakeUniforms{
        .localCameraLookAndMaximumDistance = {localLookUnit, maximumDistanceMeters},
        .localCameraRightAndSolarLuminosity = {localRightUnit * tangentHalfAngleTimesAspect,
                                               surfaceUniforms.solarIrradianceAndLightingOptions.x},
        .localCameraUpAndActiveFlag = {localUpUnit * tangentHalfAngle, bakeActive ? 1.0f : 0.0f},
        .localObserverAndSolarRadiusRadians = surfaceUniforms.localObserverAndSolarRadiusRadians,
        .localSunDirectionAndScaleHeightMeters =
            {
                surfaceUniforms.localSunAndCellsPerSide.x,
                surfaceUniforms.localSunAndCellsPerSide.y,
                surfaceUniforms.localSunAndCellsPerSide.z,
                surfaceUniforms.solarIrradianceAndLightingOptions.w,
            },
        .planetRadiusAndPressureParameters =
            {
                surfaceUniforms.eyeMetersAndRadius.w,
                surfaceUniforms.solarIrradianceAndLightingOptions.z,
                surfaceUniforms.cascadeAnchorSurfacePointAndReserved.w,
                0.0f,
            },
        .localMoonDirectionAndIrradianceScale = surfaceUniforms.localMoonDirectionAndIrradianceScale,
        .chartEastWorldAndReserved = surfaceUniforms.chartEastWorldAndReserved,
        .chartUpWorldAndReserved = surfaceUniforms.chartUpWorldAndReserved,
        .chartSouthWorldAndReserved = surfaceUniforms.chartSouthWorldAndReserved,
        .atmosphericOptics = surfaceUniforms.atmosphericOptics,
    };
}

[[nodiscard]] inline AtmosphereTransmittanceBakeUniforms buildAtmosphereTransmittanceBakeUniforms(
    const PlanetSurfaceUniforms& surfaceUniforms, bool bakeActive) noexcept {
    return AtmosphereTransmittanceBakeUniforms{
        .planetRadiusScaleHeightAndPressure =
            {
                std::max(surfaceUniforms.eyeMetersAndRadius.w, 1.0f),
                std::max(surfaceUniforms.solarIrradianceAndLightingOptions.w, 1.0f),
                std::max(surfaceUniforms.solarIrradianceAndLightingOptions.z, 0.0f),
                bakeActive ? 1.0f : 0.0f,
            },
        .atmosphericOptics = surfaceUniforms.atmosphericOptics,
    };
}

[[nodiscard]] inline bool didAtmosphereTransmittanceBakeUniformsChange(
    bool hasBakedTransmittance, const AtmosphereTransmittanceBakeUniforms& previousUniforms,
    const AtmosphereTransmittanceBakeUniforms& currentUniforms) noexcept {
    return !hasBakedTransmittance ||
           std::memcmp(&previousUniforms, &currentUniforms, sizeof(AtmosphereTransmittanceBakeUniforms)) != 0;
}

} // namespace derivean::render::world
