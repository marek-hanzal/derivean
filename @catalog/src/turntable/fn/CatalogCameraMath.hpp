#pragma once

#include "specimen/schema/CatalogSpecimenDescriptor.hpp"
#include "turntable/schema/CatalogCameraState.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <numbers>

namespace derivean::catalog {

struct CatalogCameraBasis {
    glm::vec3 originMeters{0.0f, 3.0f, 8.0f};
    glm::vec3 forwardUnit{0.0f, 0.0f, -1.0f};
    glm::vec3 rightUnit{1.0f, 0.0f, 0.0f};
    glm::vec3 upUnit{0.0f, 1.0f, 0.0f};
};

[[nodiscard]] inline CatalogCameraState frameCameraForSpecimen(const CatalogSpecimenDescriptor& specimen) noexcept {
    constexpr float degreesToRadians = std::numbers::pi_v<float> / 180.0f;
    if (specimen.isMacroLandscape) {
        return CatalogCameraState{
            .targetMeters = {0.0f, specimen.defaultTargetHeightMeters, 0.0f},
            .azimuthRadians = specimen.defaultCameraAzimuthDegrees * degreesToRadians,
            .elevationRadians = specimen.defaultCameraElevationDegrees * degreesToRadians,
            .distanceMeters = specimen.defaultCameraDistanceMeters,
            .minimumDistanceMeters = 15.0f,
            .maximumDistanceMeters = 18000.0f,
            .verticalFieldOfViewRadians = 42.0f * degreesToRadians,
        };
    }
    const float minimumExtent =
        std::min({specimen.boundingBoxHalfExtentsMeters.x, specimen.boundingBoxHalfExtentsMeters.y,
                  specimen.boundingBoxHalfExtentsMeters.z});
    const float maximumExtent =
        std::max({specimen.boundingBoxHalfExtentsMeters.x, specimen.boundingBoxHalfExtentsMeters.y,
                  specimen.boundingBoxHalfExtentsMeters.z});
    return CatalogCameraState{
        .targetMeters = {0.0f, specimen.defaultTargetHeightMeters, 0.0f},
        .azimuthRadians = specimen.defaultCameraAzimuthDegrees * degreesToRadians,
        .elevationRadians = specimen.defaultCameraElevationDegrees * degreesToRadians,
        .distanceMeters = specimen.defaultCameraDistanceMeters,
        .minimumDistanceMeters = std::max(0.55f, minimumExtent * 0.75f),
        .maximumDistanceMeters = std::max(14.0f, maximumExtent * 7.5f),
        .verticalFieldOfViewRadians = 40.0f * degreesToRadians,
    };
}

[[nodiscard]] inline CatalogCameraBasis computeCatalogCameraBasis(const CatalogCameraState& camera) noexcept {
    const float cosineElevation = std::cos(camera.elevationRadians);
    const float sineElevation = std::sin(camera.elevationRadians);
    const float sineAzimuth = std::sin(camera.azimuthRadians);
    const float cosineAzimuth = std::cos(camera.azimuthRadians);
    const glm::vec3 radialOffsetUnit{
        cosineElevation * sineAzimuth,
        sineElevation,
        cosineElevation * cosineAzimuth,
    };
    const glm::vec3 originMeters = camera.targetMeters + radialOffsetUnit * camera.distanceMeters;
    const glm::vec3 forwardUnit = glm::normalize(camera.targetMeters - originMeters);
    constexpr glm::vec3 worldUpUnit{0.0f, 1.0f, 0.0f};
    const glm::vec3 rightRaw = glm::cross(forwardUnit, worldUpUnit);
    const glm::vec3 rightUnit =
        glm::length(rightRaw) > 1.0e-5f ? glm::normalize(rightRaw) : glm::vec3{1.0f, 0.0f, 0.0f};
    const glm::vec3 upUnit = glm::normalize(glm::cross(rightUnit, forwardUnit));
    return CatalogCameraBasis{
        .originMeters = originMeters,
        .forwardUnit = forwardUnit,
        .rightUnit = rightUnit,
        .upUnit = upUnit,
    };
}

inline void orbitCatalogCamera(CatalogCameraState& camera, float deltaHorizontalPixels, float deltaVerticalPixels,
                               float viewportHeightPixels) noexcept {
    const float radiansPerPixel = 4.2f / std::max(viewportHeightPixels, 240.0f);
    camera.azimuthRadians -= deltaHorizontalPixels * radiansPerPixel;
    camera.elevationRadians =
        std::clamp(camera.elevationRadians + deltaVerticalPixels * radiansPerPixel, -0.18f, 1.44f);
}

inline void panCatalogCamera(CatalogCameraState& camera, float deltaHorizontalPixels, float deltaVerticalPixels,
                             float viewportHeightPixels) noexcept {
    const CatalogCameraBasis basis = computeCatalogCameraBasis(camera);
    const float worldUnitsPerPixel =
        (2.0f * camera.distanceMeters * std::tan(0.5f * camera.verticalFieldOfViewRadians)) /
        std::max(viewportHeightPixels, 240.0f);
    camera.targetMeters -= basis.rightUnit * (deltaHorizontalPixels * worldUnitsPerPixel);
    camera.targetMeters += basis.upUnit * (deltaVerticalPixels * worldUnitsPerPixel);
    const bool isMacroScale = camera.maximumDistanceMeters >= 5000.0f;
    const float clampHorizontal = isMacroScale ? 5400.0f : (camera.maximumDistanceMeters * 0.45f);
    const float clampMinimumY = isMacroScale ? -120.0f : -2.0f;
    const float clampMaximumY = isMacroScale ? 4500.0f : (camera.maximumDistanceMeters * 0.45f);
    camera.targetMeters.x = std::clamp(camera.targetMeters.x, -clampHorizontal, clampHorizontal);
    camera.targetMeters.z = std::clamp(camera.targetMeters.z, -clampHorizontal, clampHorizontal);
    camera.targetMeters.y = std::clamp(camera.targetMeters.y, clampMinimumY, clampMaximumY);
}

inline void flyCatalogCamera(CatalogCameraState& camera, float forwardInput, float rightInput, float verticalInput,
                             float speedMultiplier, float deltaSeconds) noexcept {
    if (deltaSeconds <= 0.0f || (forwardInput == 0.0f && rightInput == 0.0f && verticalInput == 0.0f)) {
        return;
    }
    const CatalogCameraBasis basis = computeCatalogCameraBasis(camera);
    const float baseSpeedMetersPerSecond = std::clamp(camera.distanceMeters * 0.48f, 14.0f, 3400.0f);
    const float displacementMeters = baseSpeedMetersPerSecond * speedMultiplier * deltaSeconds;
    camera.targetMeters += basis.forwardUnit * (forwardInput * displacementMeters);
    camera.targetMeters += basis.rightUnit * (rightInput * displacementMeters);
    camera.targetMeters.y += verticalInput * displacementMeters;
    const float clampHorizontal = camera.maximumDistanceMeters >= 5000.0f ? 5400.0f : 48.0f;
    camera.targetMeters.x = std::clamp(camera.targetMeters.x, -clampHorizontal, clampHorizontal);
    camera.targetMeters.z = std::clamp(camera.targetMeters.z, -clampHorizontal, clampHorizontal);
    camera.targetMeters.y = std::clamp(camera.targetMeters.y, -120.0f, 4500.0f);
}

inline void zoomCatalogCamera(CatalogCameraState& camera, float wheelSteps) noexcept {
    const float zoomScale = std::pow(0.88f, wheelSteps);
    camera.distanceMeters =
        std::clamp(camera.distanceMeters * zoomScale, camera.minimumDistanceMeters, camera.maximumDistanceMeters);
}

} // namespace derivean::catalog
