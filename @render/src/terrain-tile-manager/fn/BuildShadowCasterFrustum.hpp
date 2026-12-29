#pragma once

#include "cascade-shadows/constant/CascadeShadowSettings.hpp"
#include "cascade-shadows/fn/DirectionalShadowMatrixHelpers.hpp"
#include "planet-surface/schema/PlanetSurfaceUniforms.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-volumetric-terrain/fn/VolumetricTerrainBrickCulling.hpp"

#include <array>
#include <cmath>
#include <cstddef>
#include <glm/geometric.hpp>
#include <glm/mat4x4.hpp>
#include <glm/vec3.hpp>
#include <glm/vec4.hpp>

namespace derivean::render::terrainTileManager::detail {

struct DirectionalShadowCasterFrustum {
    std::array<glm::vec4, 6U> planes{};
    std::size_t planeCount = 0U;
    bool active = false;
};

// Builds a conservative eye-relative orthographic frustum enclosing all 4 cascade shadow slices (0..4,800 m) plus
// sunward caster pullback so off-screen mountain ridges and canyon walls cast complete shadows without compiling
// unrelated down-sun off-screen tiles.
[[nodiscard]] inline DirectionalShadowCasterFrustum buildOuterShadowCasterFrustum(
    const engine::surfaceExplorer::SurfaceExplorer& explorer,
    const world::PlanetSurfaceUniforms& surfaceUniforms) noexcept {
    DirectionalShadowCasterFrustum frustum{};
    const world::ActiveDirectionalShadowCaster caster = world::selectDirectionalShadowCaster(surfaceUniforms);
    if (!caster.active) {
        return frustum;
    }

    const double yawRadians = engine::surfaceExplorer::surfaceChartYawRadians(explorer);
    const double cosinePitch = std::cos(explorer.pitchRadians);
    const glm::dvec3 cameraForwardUnit = glm::normalize(glm::dvec3{
        std::sin(yawRadians) * cosinePitch,
        std::sin(explorer.pitchRadians),
        -std::cos(yawRadians) * cosinePitch,
    });
    const glm::dvec3 lightBackUnit = caster.directionToLightUnit;
    const glm::dvec3 referenceUp =
        std::abs(lightBackUnit.y) < 0.999 ? glm::dvec3{0.0, 1.0, 0.0} : glm::dvec3{0.0, 0.0, 1.0};
    const glm::dvec3 lightRightUnit = glm::normalize(glm::cross(referenceUp, lightBackUnit));
    const glm::dvec3 lightUpUnit = glm::cross(lightBackUnit, lightRightUnit);

    const double outerSplitFarMeters = static_cast<double>(world::cascadeShadowSplitFarMeters.back());
    const double conservativeHalfExtentMeters = outerSplitFarMeters * 1.32;
    const glm::dvec3 sphereCenterOffsetMeters = cameraForwardUnit * outerSplitFarMeters;
    const glm::dvec3 eyeRelativeOffsets{
        -glm::dot(sphereCenterOffsetMeters, lightRightUnit),
        -glm::dot(sphereCenterOffsetMeters, lightUpUnit),
        -glm::dot(sphereCenterOffsetMeters, lightBackUnit),
    };
    const double nearTowardLightMeters = conservativeHalfExtentMeters + world::cascadeShadowCasterPullbackMeters;
    const double farAwayFromLightMeters = conservativeHalfExtentMeters + world::cascadeShadowReceiverDepthMarginMeters;
    const double depthRangeMeters = nearTowardLightMeters + farAwayFromLightMeters;

    const glm::mat4 lightViewProjection = world::buildEyeRelativeLightOrthographicMatrix(
        lightRightUnit, lightUpUnit, lightBackUnit, eyeRelativeOffsets, conservativeHalfExtentMeters,
        nearTowardLightMeters, depthRangeMeters);
    frustum.planeCount = world::extractVolumetricClipFrustumPlanes(lightViewProjection, false, frustum.planes);
    frustum.active = true;
    return frustum;
}

} // namespace derivean::render::terrainTileManager::detail
