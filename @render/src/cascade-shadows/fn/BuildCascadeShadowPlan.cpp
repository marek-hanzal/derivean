#include "cascade-shadows/fn/BuildCascadeShadowPlan.hpp"

#include "cascade-shadows/constant/CascadeShadowSettings.hpp"
#include "cascade-shadows/fn/DirectionalShadowMatrixHelpers.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>

namespace derivean::render::world {
namespace {

// Computes the exact minimal rotation-invariant bounding sphere of a symmetric camera frustum slice [nearMeters,
// farMeters].
void computeFrustumSliceBoundingSphere(double nearMeters, double farMeters, double tangentHalfVertical,
                                       double tangentHalfHorizontal, double& centerForwardDistanceMetersOut,
                                       double& boundingRadiusMetersOut) noexcept {
    const double diagonalTangentSquared =
        tangentHalfHorizontal * tangentHalfHorizontal + tangentHalfVertical * tangentHalfVertical;
    const double equidistantCenter = 0.5 * (nearMeters + farMeters) * (1.0 + diagonalTangentSquared);
    if (equidistantCenter <= farMeters) {
        centerForwardDistanceMetersOut = equidistantCenter;
        const double deltaToFar = farMeters - equidistantCenter;
        boundingRadiusMetersOut = std::sqrt(farMeters * farMeters * diagonalTangentSquared + deltaToFar * deltaToFar);
    } else {
        centerForwardDistanceMetersOut = farMeters;
        boundingRadiusMetersOut = farMeters * std::sqrt(diagonalTangentSquared);
    }
    // Quantize radius upward to 1/16 m increments plus 1/16 m filter margin so worldUnitsPerTexel is strictly
    // invariant to camera orientation and PCF disk taps near frustum edges remain inside [0, 1].
    boundingRadiusMetersOut = std::ceil(boundingRadiusMetersOut * 16.0) / 16.0 + 0.0625;
}

} // namespace

CascadeShadowFramePlan buildCascadeShadowFramePlan(const engine::surfaceExplorer::SurfaceExplorerView& explorerView,
                                                   const glm::dvec3& /*cameraViewUp*/, float verticalFieldOfViewRadians,
                                                   float aspectRatio,
                                                   const PlanetSurfaceUniforms& surfaceUniforms) noexcept {
    CascadeShadowFramePlan plan{};
    const glm::dvec3 rawLookDirection = explorerView.look;
    const double lookLength = glm::length(rawLookDirection);
    const glm::dvec3 cameraForwardUnit =
        lookLength > 1.0e-5 ? (rawLookDirection / lookLength) : glm::dvec3{0.0, 0.0, -1.0};
    plan.shaderUniforms.cameraForwardAndInverseResolution = {
        static_cast<float>(cameraForwardUnit.x),
        static_cast<float>(cameraForwardUnit.y),
        static_cast<float>(cameraForwardUnit.z),
        1.0f / static_cast<float>(cascadeShadowMapResolution),
    };
    plan.shaderUniforms.activeAndBlendParameters = {
        0.0f,
        0.0f,
        cascadeShadowHorizonBlendStartMeters,
        cascadeShadowHorizonBlendEndMeters,
    };

    const ActiveDirectionalShadowCaster caster = selectDirectionalShadowCaster(surfaceUniforms);
    if (!caster.active || !(verticalFieldOfViewRadians > 0.01f) || !(aspectRatio > 0.01f)) {
        return plan;
    }

    const glm::dvec3 lightBackUnit = caster.directionToLightUnit;
    const glm::dvec3 referenceUp =
        std::abs(lightBackUnit.y) < 0.999 ? glm::dvec3{0.0, 1.0, 0.0} : glm::dvec3{0.0, 0.0, 1.0};
    const glm::dvec3 lightRightUnit = glm::normalize(glm::cross(referenceUp, lightBackUnit));
    const glm::dvec3 lightUpUnit = glm::cross(lightBackUnit, lightRightUnit);

    const double clampedAspectRatio = std::clamp(static_cast<double>(aspectRatio), 0.25, 8.0);
    const double tangentHalfVertical = std::tan(0.5 * static_cast<double>(verticalFieldOfViewRadians));
    const double tangentHalfHorizontal = tangentHalfVertical * clampedAspectRatio;

    const glm::dvec3 eyeChartMeters = explorerView.eyeMeters;
    const double eyeLightX = glm::dot(eyeChartMeters, lightRightUnit);
    const double eyeLightY = glm::dot(eyeChartMeters, lightUpUnit);
    const double eyeLightZ = glm::dot(eyeChartMeters, lightBackUnit);
    const double resolutionScalar = static_cast<double>(cascadeShadowMapResolution);

    double sliceNearMeters = static_cast<double>(cascadeShadowNearPlaneMeters);
    for (std::uint32_t cascadeIndex = 0U; cascadeIndex < cascadeShadowLayerCount; ++cascadeIndex) {
        const double sliceFarMeters = static_cast<double>(cascadeShadowSplitFarMeters[cascadeIndex]);
        double centerForwardDistanceMeters = 0.0;
        double boundingRadiusMeters = 1.0;
        computeFrustumSliceBoundingSphere(sliceNearMeters, sliceFarMeters, tangentHalfVertical, tangentHalfHorizontal,
                                          centerForwardDistanceMeters, boundingRadiusMeters);

        const double worldUnitsPerTexel = (2.0 * boundingRadiusMeters) / resolutionScalar;
        const glm::dvec3 sphereCenterChartMeters = eyeChartMeters + cameraForwardUnit * centerForwardDistanceMeters;
        const double rawCenterLightX = glm::dot(sphereCenterChartMeters, lightRightUnit);
        const double rawCenterLightY = glm::dot(sphereCenterChartMeters, lightUpUnit);
        const double rawCenterLightZ = glm::dot(sphereCenterChartMeters, lightBackUnit);

        const double snappedCenterLightX = std::floor(rawCenterLightX / worldUnitsPerTexel) * worldUnitsPerTexel;
        const double snappedCenterLightY = std::floor(rawCenterLightY / worldUnitsPerTexel) * worldUnitsPerTexel;
        const double snappedCenterLightZ = std::floor(rawCenterLightZ / worldUnitsPerTexel) * worldUnitsPerTexel;

        const glm::dvec3 eyeRelativeOffsets{
            eyeLightX - snappedCenterLightX,
            eyeLightY - snappedCenterLightY,
            eyeLightZ - snappedCenterLightZ,
        };
        const double nearTowardLightMeters = boundingRadiusMeters + cascadeShadowCasterPullbackMeters;
        const double farAwayFromLightMeters = boundingRadiusMeters + cascadeShadowReceiverDepthMarginMeters;
        const double depthRangeMeters = nearTowardLightMeters + farAwayFromLightMeters;

        plan.shaderUniforms.lightViewProjectionMatrices[cascadeIndex] =
            buildEyeRelativeLightOrthographicMatrix(lightRightUnit, lightUpUnit, lightBackUnit, eyeRelativeOffsets,
                                                    boundingRadiusMeters, nearTowardLightMeters, depthRangeMeters);
        plan.shaderUniforms.cascadeMetrics[cascadeIndex] = {
            static_cast<float>(sliceFarMeters),
            static_cast<float>(worldUnitsPerTexel),
            static_cast<float>(depthRangeMeters),
            cascadeShadowNormalOffsetScales[cascadeIndex],
        };
        plan.boundingSphereRadiiMeters[cascadeIndex] = boundingRadiusMeters;
        plan.worldUnitsPerTexel[cascadeIndex] = worldUnitsPerTexel;
        plan.snappedLightCentersMeters[cascadeIndex] = {snappedCenterLightX, snappedCenterLightY};
        plan.snappedLightDepthCentersMeters[cascadeIndex] = snappedCenterLightZ;
        sliceNearMeters = sliceFarMeters;
    }

    plan.shadowPassActive = true;
    plan.activeLightDirectionUnit = caster.directionToLightUnit;
    plan.shaderUniforms.activeAndBlendParameters.x = 1.0f;
    plan.shaderUniforms.activeAndBlendParameters.y = caster.selector;
    return plan;
}

} // namespace derivean::render::world
