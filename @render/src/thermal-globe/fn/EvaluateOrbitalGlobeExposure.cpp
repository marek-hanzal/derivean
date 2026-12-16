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

constexpr double flatInspectionDaylightMeanIrradiance = 0.90;

[[nodiscard]] bool sampleCoarseOrbitalExposureLuminance(const PlanetSurfaceMap& regionalMap,
                                                        const glm::dvec3& sphereDirection, double& albedoLuminanceOut,
                                                        double& emissionLuminanceOut) noexcept {
    const std::uint32_t longitudeBins = regionalMap.coarseExposureLongitudeBins;
    const std::uint32_t latitudeBins = regionalMap.coarseExposureSineLatitudeBins;
    const std::size_t expectedSize = static_cast<std::size_t>(longitudeBins) * latitudeBins;
    if (longitudeBins < 2U || latitudeBins < 2U || regionalMap.coarseExposureLuminanceGrid.size() != expectedSize) {
        return false;
    }

    const double longitudeRadians = std::atan2(-sphereDirection.z, sphereDirection.x);
    const double wrappedLongitude =
        longitudeRadians < 0.0 ? (longitudeRadians + 2.0 * std::numbers::pi) : longitudeRadians;
    const double continuousLongitude =
        (wrappedLongitude / (2.0 * std::numbers::pi)) * static_cast<double>(longitudeBins) - 0.5;
    const double flooredLongitude = std::floor(continuousLongitude);
    const double weightEast = continuousLongitude - flooredLongitude;
    const auto wrappedBin = [longitudeBins](std::int64_t index) noexcept {
        const std::int64_t modulo = index % static_cast<std::int64_t>(longitudeBins);
        return static_cast<std::size_t>(modulo < 0 ? (modulo + static_cast<std::int64_t>(longitudeBins)) : modulo);
    };
    const std::size_t firstLongitude = wrappedBin(static_cast<std::int64_t>(flooredLongitude));
    const std::size_t secondLongitude = wrappedBin(static_cast<std::int64_t>(flooredLongitude) + 1);

    const double sineLatitudeUnit = std::clamp(0.5 * (sphereDirection.y + 1.0), 0.0, 1.0);
    const double continuousLatitude = std::clamp(sineLatitudeUnit * static_cast<double>(latitudeBins) - 0.5, 0.0,
                                                 static_cast<double>(latitudeBins - 1U));
    const auto firstLatitude = static_cast<std::size_t>(std::floor(continuousLatitude));
    const std::size_t secondLatitude = std::min<std::size_t>(firstLatitude + 1U, latitudeBins - 1U);
    const double weightNorth = continuousLatitude - static_cast<double>(firstLatitude);

    const auto readBin = [&](std::size_t latitudeIndex, std::size_t longitudeIndex) noexcept {
        return regionalMap.coarseExposureLuminanceGrid[latitudeIndex * longitudeBins + longitudeIndex];
    };
    const glm::vec2 southWest = readBin(firstLatitude, firstLongitude);
    const glm::vec2 southEast = readBin(firstLatitude, secondLongitude);
    const glm::vec2 northWest = readBin(secondLatitude, firstLongitude);
    const glm::vec2 northEast = readBin(secondLatitude, secondLongitude);

    const double weightSouthWest = (1.0 - weightEast) * (1.0 - weightNorth);
    const double weightSouthEast = weightEast * (1.0 - weightNorth);
    const double weightNorthWest = (1.0 - weightEast) * weightNorth;
    const double weightNorthEast = weightEast * weightNorth;
    albedoLuminanceOut = weightSouthWest * southWest.x + weightSouthEast * southEast.x + weightNorthWest * northWest.x +
                         weightNorthEast * northEast.x;
    emissionLuminanceOut = weightSouthWest * southWest.y + weightSouthEast * southEast.y +
                           weightNorthWest * northWest.y + weightNorthEast * northEast.y;
    return true;
}

[[nodiscard]] double evaluateGlobeDirectionSampleLuminance(
    const PlanetSurfaceMap& regionalMap, const glm::dvec3& sphereDirection, const glm::dvec3& sunDirectionUnit,
    double solarIrradianceScale, bool daylightEnabled, double emissivity, std::uint32_t& triangleHintInOut) noexcept {
    double albedoLuminance = 0.0;
    double rawEmissionLuminance = 0.0;
    if (!sampleCoarseOrbitalExposureLuminance(regionalMap, sphereDirection, albedoLuminance, rawEmissionLuminance)) {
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
        albedoLuminance = computeRec709LinearLuminance(matteAlbedo);
        rawEmissionLuminance = computePhysicalBlackbodyLinearLuminance(temperatureKelvin);
    }

    const double sunCosine = std::max(0.0, glm::dot(sphereDirection, sunDirectionUnit));
    const double reflectedIrradiance =
        daylightEnabled ? (0.018 + 1.15 * sunCosine * solarIrradianceScale) : flatInspectionDaylightMeanIrradiance;
    const double reflectedLuminance = albedoLuminance * reflectedIrradiance;
    const double emissionLuminance = rawEmissionLuminance * std::max(emissivity, 0.0);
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
