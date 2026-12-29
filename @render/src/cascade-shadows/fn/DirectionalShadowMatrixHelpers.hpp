#pragma once

#include "cascade-shadows/constant/CascadeShadowSettings.hpp"
#include "planet-surface/schema/PlanetSurfaceUniforms.hpp"

#include <cmath>
#include <glm/geometric.hpp>
#include <glm/mat4x4.hpp>
#include <glm/vec3.hpp>

namespace derivean::render::world {

struct ActiveDirectionalShadowCaster {
    glm::dvec3 directionToLightUnit{0.0, 1.0, 0.0};
    float selector = 0.0f;
    bool active = false;
};

[[nodiscard]] inline ActiveDirectionalShadowCaster selectDirectionalShadowCaster(
    const PlanetSurfaceUniforms& surfaceUniforms) noexcept {
    const glm::dvec3 observerFromPlanetCenter{
        static_cast<double>(surfaceUniforms.localObserverAndSolarRadiusRadians.x),
        static_cast<double>(surfaceUniforms.localObserverAndSolarRadiusRadians.y),
        static_cast<double>(surfaceUniforms.localObserverAndSolarRadiusRadians.z),
    };
    const double observerDistance = glm::length(observerFromPlanetCenter);
    const glm::dvec3 localRadialUp =
        observerDistance > 1.0e-5 ? (observerFromPlanetCenter / observerDistance) : glm::dvec3{0.0, 1.0, 0.0};

    const float solarIrradianceScale = surfaceUniforms.solarIrradianceAndLightingOptions.x;
    const glm::dvec3 rawSunDirection{
        static_cast<double>(surfaceUniforms.localSunAndCellsPerSide.x),
        static_cast<double>(surfaceUniforms.localSunAndCellsPerSide.y),
        static_cast<double>(surfaceUniforms.localSunAndCellsPerSide.z),
    };
    const double sunDirectionLength = glm::length(rawSunDirection);
    if (solarIrradianceScale > cascadeShadowMinimumLightIrradianceScale && sunDirectionLength > 1.0e-5) {
        const glm::dvec3 sunDirectionUnit = rawSunDirection / sunDirectionLength;
        if (glm::dot(localRadialUp, sunDirectionUnit) > cascadeShadowSunHorizonDotThreshold) {
            return {sunDirectionUnit, 1.0f, true};
        }
    }

    const float lunarIrradianceScale = surfaceUniforms.localMoonDirectionAndIrradianceScale.w;
    const glm::dvec3 rawMoonDirection{
        static_cast<double>(surfaceUniforms.localMoonDirectionAndIrradianceScale.x),
        static_cast<double>(surfaceUniforms.localMoonDirectionAndIrradianceScale.y),
        static_cast<double>(surfaceUniforms.localMoonDirectionAndIrradianceScale.z),
    };
    const double moonDirectionLength = glm::length(rawMoonDirection);
    if (lunarIrradianceScale > cascadeShadowMinimumLightIrradianceScale && moonDirectionLength > 1.0e-5) {
        const glm::dvec3 moonDirectionUnit = rawMoonDirection / moonDirectionLength;
        if (glm::dot(localRadialUp, moonDirectionUnit) > cascadeShadowMoonHorizonDotThreshold) {
            return {moonDirectionUnit, 2.0f, true};
        }
    }

    return {};
}

[[nodiscard]] inline glm::mat4 buildEyeRelativeLightOrthographicMatrix(
    const glm::dvec3& lightRightUnit, const glm::dvec3& lightUpUnit, const glm::dvec3& lightBackUnit,
    const glm::dvec3& eyeRelativeOriginOffsetsMeters, double halfExtentMeters, double nearTowardLightMeters,
    double depthRangeMeters) noexcept {
    const double inverseHalfExtent = 1.0 / halfExtentMeters;
    const double inverseDepthRange = 1.0 / depthRangeMeters;

    glm::mat4 matrix(0.0f);
    matrix[0][0] = static_cast<float>(lightRightUnit.x * inverseHalfExtent);
    matrix[1][0] = static_cast<float>(lightRightUnit.y * inverseHalfExtent);
    matrix[2][0] = static_cast<float>(lightRightUnit.z * inverseHalfExtent);
    matrix[3][0] = static_cast<float>(eyeRelativeOriginOffsetsMeters.x * inverseHalfExtent);

    matrix[0][1] = static_cast<float>(lightUpUnit.x * inverseHalfExtent);
    matrix[1][1] = static_cast<float>(lightUpUnit.y * inverseHalfExtent);
    matrix[2][1] = static_cast<float>(lightUpUnit.z * inverseHalfExtent);
    matrix[3][1] = static_cast<float>(eyeRelativeOriginOffsetsMeters.y * inverseHalfExtent);

    // Standard [0, 1] orthographic depth: clipZ = 0.0 at +nearTowardLightMeters (closest to Sun/Moon),
    // clipZ = 1.0 at -(depthRangeMeters - nearTowardLightMeters) (farthest down light ray).
    matrix[0][2] = static_cast<float>(-lightBackUnit.x * inverseDepthRange);
    matrix[1][2] = static_cast<float>(-lightBackUnit.y * inverseDepthRange);
    matrix[2][2] = static_cast<float>(-lightBackUnit.z * inverseDepthRange);
    matrix[3][2] = static_cast<float>((nearTowardLightMeters - eyeRelativeOriginOffsetsMeters.z) * inverseDepthRange);

    matrix[3][3] = 1.0f;
    return matrix;
}

} // namespace derivean::render::world
