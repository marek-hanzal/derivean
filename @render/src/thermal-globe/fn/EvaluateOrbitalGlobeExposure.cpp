#include "thermal-globe/fn/EvaluateOrbitalGlobeExposure.hpp"

#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"
#include "world/fn/PhysicalCameraExposure.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec4.hpp>
#include <numbers>

namespace derivean::render::world {
namespace {

[[nodiscard]] double evaluateGlobeDirectionSampleLuminance(
    const PlanetSurfaceMap& regionalMap, const glm::dvec3& sphereDirection, const glm::dvec3& sunDirectionUnit,
    double solarIrradianceScale, bool daylightEnabled, double emissivity, std::uint32_t& triangleHintInOut) noexcept {
    const core::Vector3Double queryDirection{sphereDirection.x, sphereDirection.y, sphereDirection.z};
    const auto location = derivean::world::voronoiSphere::locateDelaunayBarycentricWithHint(
        *regionalMap.grid, queryDirection, triangleHintInOut);
    glm::vec3 matteAlbedo{0.0f};
    double temperatureKelvin = 0.0;
    for (std::size_t vertexSlot = 0U; vertexSlot < 3U; ++vertexSlot) {
        const std::uint32_t cellIndex = location.vertexCellIndices[vertexSlot];
        const double weight = location.barycentricWeights[vertexSlot];
        if (cellIndex < regionalMap.naturalAlbedoAndTemperature.size()) {
            const glm::vec4 record = regionalMap.naturalAlbedoAndTemperature[cellIndex];
            matteAlbedo += static_cast<float>(weight) * glm::vec3{record.x, record.y, record.z};
            temperatureKelvin += weight * static_cast<double>(record.w);
        }
    }
    const double sunCosine = std::max(0.0, glm::dot(sphereDirection, sunDirectionUnit));
    const double reflectedIrradiance = daylightEnabled ? (0.018 + 1.15 * sunCosine * solarIrradianceScale) : 0.018;
    const double reflectedLuminance = computeRec709LinearLuminance(matteAlbedo) * reflectedIrradiance;
    const double emissionLuminance =
        computePhysicalBlackbodyLinearLuminance(temperatureKelvin) * std::max(emissivity, 0.0);
    return reflectedLuminance + emissionLuminance;
}

} // namespace

float evaluateOrbitalGlobeCameraExposure(const PlanetSurfaceMap* regionalMap, const engine::camera::CameraState& camera,
                                         const glm::mat4& inverseViewProjection, const glm::vec3& cameraPosition,
                                         float globeRadius, glm::vec2 flatMapScale, float emissivity,
                                         const SpaceSkyLayout& skyLayout, bool diagnosticOverlayActive) noexcept {
    if (diagnosticOverlayActive || regionalMap == nullptr || regionalMap->grid == nullptr ||
        regionalMap->grid->totalCellCount == 0U || !(globeRadius > 0.0f)) {
        return nominalCameraExposureScale;
    }

    const glm::dvec3 sunDirectionUnit = glm::normalize(glm::dvec3{skyLayout.sunDirectionAndIrradianceScale.x,
                                                                  skyLayout.sunDirectionAndIrradianceScale.y,
                                                                  skyLayout.sunDirectionAndIrradianceScale.z});
    const double solarIrradianceScale = std::max(0.0, static_cast<double>(skyLayout.sunDirectionAndIrradianceScale.w));
    const double safeEmissivity = std::max(0.0, static_cast<double>(emissivity));
    std::uint32_t triangleHint = engine::surfaceExplorer::invalidDelaunayTriangleHint;

    return meterCenterWeightedViewportExposure([&](double horizontalNormalized, double verticalNormalized) noexcept {
        if (camera.orbitalFlatMapEnabled) {
            const double mapCoordinateX = horizontalNormalized / std::max(static_cast<double>(flatMapScale.x), 1.0e-5);
            const double mapCoordinateY = verticalNormalized / std::max(static_cast<double>(flatMapScale.y), 1.0e-5);
            if (std::abs(mapCoordinateX) > 1.0) {
                return backgroundSpaceSkyLuminance;
            }
            const double longitudeRadians =
                mapCoordinateX * std::numbers::pi + static_cast<double>(camera.orbitalFlatCenterLongitudeRadians);
            const double latitudeRadians = std::clamp(mapCoordinateY * (0.5 * std::numbers::pi) +
                                                          static_cast<double>(camera.orbitalFlatCenterLatitudeRadians),
                                                      -0.5 * std::numbers::pi, 0.5 * std::numbers::pi);
            const double cosineLatitude = std::cos(latitudeRadians);
            const glm::dvec3 sphereDirection{
                cosineLatitude * std::cos(longitudeRadians),
                std::sin(latitudeRadians),
                -cosineLatitude * std::sin(longitudeRadians),
            };
            return evaluateGlobeDirectionSampleLuminance(*regionalMap, sphereDirection, sunDirectionUnit,
                                                         solarIrradianceScale, camera.orbitalDaylightEnabled,
                                                         safeEmissivity, triangleHint);
        }

        const glm::vec4 farClipPoint{static_cast<float>(horizontalNormalized), static_cast<float>(verticalNormalized),
                                     0.0f, 1.0f};
        const glm::vec4 nearClipPoint{static_cast<float>(horizontalNormalized), static_cast<float>(verticalNormalized),
                                      1.0f, 1.0f};
        const glm::vec4 farWorldHomogeneous = inverseViewProjection * farClipPoint;
        const glm::vec4 nearWorldHomogeneous = inverseViewProjection * nearClipPoint;
        const glm::dvec3 farWorld = glm::dvec3(farWorldHomogeneous) / static_cast<double>(farWorldHomogeneous.w);
        const glm::dvec3 nearWorld = glm::dvec3(nearWorldHomogeneous) / static_cast<double>(nearWorldHomogeneous.w);
        const glm::dvec3 rayDirectionUnit = glm::normalize(farWorld - nearWorld);
        double hitDistance = 0.0;
        if (!intersectOriginCenteredSphere(glm::dvec3(cameraPosition), rayDirectionUnit,
                                           static_cast<double>(globeRadius), hitDistance)) {
            return backgroundSpaceSkyLuminance;
        }
        const glm::dvec3 sphereDirection = glm::normalize(glm::dvec3(cameraPosition) + rayDirectionUnit * hitDistance);
        return evaluateGlobeDirectionSampleLuminance(*regionalMap, sphereDirection, sunDirectionUnit,
                                                     solarIrradianceScale, camera.orbitalDaylightEnabled,
                                                     safeEmissivity, triangleHint);
    });
}

} // namespace derivean::render::world
