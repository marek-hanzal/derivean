#pragma once

#include "planet-surface/schema/AtmosphereLookupUniforms.hpp"
#include "planet-surface/schema/PlanetSurfacePreparedFrame.hpp"
#include "world/fn/SpectralRayleighOptics.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>

namespace derivean::render::world {

inline constexpr float minimumAerialFroxelDistanceMeters = 65536.0f;
inline constexpr float maximumAerialFroxelDistanceMeters = 262144.0f;
inline constexpr float horizonMarginDistanceMeters = 16000.0f;

// Computes the normalized 8-band CIE 1931 -> Rec.2020 -> Rec.709 sunset afterglow chromaticity (airmass 26.0 Rayleigh
// + horizon 11.6x stratospheric Chappuis ozone, matching SurfaceAtmosphericLighting.slang identically).
[[nodiscard]] inline glm::vec3 evaluateNormalizedSunsetAfterglowRgb(float rayleighOpticalDepth550,
                                                                    float ozoneColumnScale = 0.0f) noexcept {
    const glm::dvec3 afterglowChromaticity = evaluateSpectralDirectSolarTransmittanceRgb(
        26.0, 0.0, 0.0, static_cast<double>(std::max(rayleighOpticalDepth550, 0.0f)), glm::dvec3{0.0},
        11.6 * static_cast<double>(std::max(ozoneColumnScale, 0.0f)));
    const double peakChannel = std::max({afterglowChromaticity.x, afterglowChromaticity.y, afterglowChromaticity.z});
    return peakChannel > 1.0e-5 ? glm::vec3(afterglowChromaticity / peakChannel) : glm::vec3{1.0f, 0.55f, 0.25f};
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
                skyUniforms.observerPositionMeters.w,
            },
        .localMoonDirectionAndIrradianceScale = surfaceUniforms.localMoonDirectionAndIrradianceScale,
        .chartEastWorldAndReserved = {surfaceUniforms.chartEastWorldAndReserved.x,
                                      surfaceUniforms.chartEastWorldAndReserved.y,
                                      surfaceUniforms.chartEastWorldAndReserved.z,
                                      surfaceUniforms.solarIrradianceAndLightingOptions.y},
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
    return !hasBakedTransmittance || !(previousUniforms == currentUniforms);
}

} // namespace derivean::render::world
