#include "planet-surface/fn/EvaluatePlanetSurfaceExposure.hpp"

#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "world/fn/PhysicalCameraExposure.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>

namespace derivean::render::world {

float evaluatePlanetSurfaceCameraExposure(const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                          const engine::surfaceExplorer::SurfaceExplorerView& view,
                                          const glm::dvec3& viewUp, double planetRadiusMeters,
                                          float tangentHalfFieldOfView, float aspectRatio,
                                          const SpaceSkyLayout& skyLayout,
                                          const engine::surfaceExplorer::SurfaceRelief* relief,
                                          const PlanetSurfaceDrawOptions& options) noexcept {
    if (relief == nullptr || !(planetRadiusMeters > 0.0)) {
        return nominalCameraExposureScale;
    }

    const glm::dvec3 observerFromCenter = view.eyeMeters + glm::dvec3{0.0, planetRadiusMeters, 0.0};
    const double observerRadiusMeters = glm::length(observerFromCenter);
    if (!(observerRadiusMeters > 0.0)) {
        return nominalCameraExposureScale;
    }

    std::uint32_t triangleHint = engine::surfaceExplorer::invalidDelaunayTriangleHint;
    const glm::dvec3 nadirWorldDirection =
        engine::surfaceExplorer::surfaceDirectionToWorld(explorer, observerFromCenter / observerRadiusMeters);
    double referenceGroundElevationMeters = 0.0;
    static_cast<void>(engine::surfaceExplorer::sampleSurfaceReliefWithHint(*relief, nadirWorldDirection, triangleHint,
                                                                           &referenceGroundElevationMeters));
    const double referenceSphereRadiusMeters =
        std::min(planetRadiusMeters + referenceGroundElevationMeters, observerRadiusMeters - 0.05);

    const glm::dvec3 sunDirectionUnit = glm::normalize(glm::dvec3{skyLayout.sunDirectionAndIrradianceScale.x,
                                                                  skyLayout.sunDirectionAndIrradianceScale.y,
                                                                  skyLayout.sunDirectionAndIrradianceScale.z});
    const double solarIrradianceScale = std::max(0.0, static_cast<double>(skyLayout.sunDirectionAndIrradianceScale.w));
    const bool hasLocalFlow =
        relief->localFlow && engine::surfaceExplorer::hasValidLocalSurfaceFlowSnapshot(*relief->localFlow);

    return meterCenterWeightedViewportExposure([&](double horizontalNormalized, double verticalNormalized) noexcept {
        const glm::dvec3 localRay =
            glm::normalize(view.look +
                           view.right * (horizontalNormalized * static_cast<double>(tangentHalfFieldOfView) *
                                         static_cast<double>(aspectRatio)) +
                           viewUp * (verticalNormalized * static_cast<double>(tangentHalfFieldOfView)));

        double hitDistanceMeters = 0.0;
        if (!intersectOriginCenteredSphere(observerFromCenter, localRay, referenceSphereRadiusMeters,
                                           hitDistanceMeters)) {
            return backgroundSpaceSkyLuminance;
        }
        glm::dvec3 hitWorldDirection = engine::surfaceExplorer::surfaceDirectionToWorld(
            explorer, glm::normalize(observerFromCenter + localRay * hitDistanceMeters));
        double sampledElevationMeters = referenceGroundElevationMeters;
        auto sample = engine::surfaceExplorer::sampleSurfaceReliefWithHint(*relief, hitWorldDirection, triangleHint,
                                                                           &sampledElevationMeters);
        const double refinedRadiusMeters =
            std::min(planetRadiusMeters + sampledElevationMeters, observerRadiusMeters - 0.05);
        if (std::abs(refinedRadiusMeters - referenceSphereRadiusMeters) > 2.0 &&
            intersectOriginCenteredSphere(observerFromCenter, localRay, refinedRadiusMeters, hitDistanceMeters)) {
            hitWorldDirection = engine::surfaceExplorer::surfaceDirectionToWorld(
                explorer, glm::normalize(observerFromCenter + localRay * hitDistanceMeters));
            sample = engine::surfaceExplorer::sampleSurfaceReliefWithHint(*relief, hitWorldDirection, triangleHint,
                                                                          &sampledElevationMeters);
        }

        glm::dvec2 localFlowMeters{};
        const bool insideLocalFlow =
            hasLocalFlow &&
            engine::surfaceExplorer::projectDirectionOntoLocalFlowPatch(*relief->localFlow, hitWorldDirection,
                                                                        localFlowMeters) &&
            std::hypot(localFlowMeters.x, localFlowMeters.y) < relief->localFlow->halfExtentMeters;
        const double renderedTemperatureKelvin =
            insideLocalFlow
                ? static_cast<double>(sample.surfaceTemperatureKelvin)
                : static_cast<double>(std::max(sample.surfaceTemperatureKelvin, sample.volcanicVentTemperatureKelvin));

        const double sunCosine = std::max(0.0, glm::dot(hitWorldDirection, sunDirectionUnit));
        const double reflectedIrradiance =
            options.daylightEnabled ? (0.036 + 1.15 * sunCosine * solarIrradianceScale) : 0.036;
        const double reflectedLuminance = computeRec709LinearLuminance(sample.matteAlbedoRgb) * reflectedIrradiance;
        const double emissionLuminance = computePhysicalBlackbodyLinearLuminance(renderedTemperatureKelvin);
        return reflectedLuminance + emissionLuminance;
    });
}

} // namespace derivean::render::world
