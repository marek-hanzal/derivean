#pragma once

#include "surface-explorer/fn/ProjectSurfaceChart.hpp"
#include "surface-explorer/schema/SurfaceExplorerView.hpp"
#include "surface-rock-formations/constant/RockFormationConstants.hpp"
#include "surface-rock-formations/schema/RockFormationTileMesh.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>

namespace derivean::render::world {

using RockFormationFrustumPlanes = std::array<glm::dvec3, 5U>;

[[nodiscard]] inline RockFormationFrustumPlanes buildRockFormationFrustumPlanes(
    const engine::surfaceExplorer::SurfaceExplorerView& view, double tangentHalfVerticalFieldOfView,
    double aspectRatio) noexcept {
    const double safeAspectRatio = (std::isfinite(aspectRatio) && aspectRatio > 0.1) ? aspectRatio : 1.6;
    const double tangentHorizontal = tangentHalfVerticalFieldOfView * safeAspectRatio;
    const glm::dvec3 viewUp = glm::cross(view.right, view.look);
    return RockFormationFrustumPlanes{
        view.look,
        view.look * tangentHorizontal + view.right,
        view.look * tangentHorizontal - view.right,
        view.look * tangentHalfVerticalFieldOfView + viewUp,
        view.look * tangentHalfVerticalFieldOfView - viewUp,
    };
}

[[nodiscard]] inline bool isRockFormationBoxInFrustum(const RockFormationFrustumPlanes& frustum,
                                                      const glm::dvec3& eyeMeters, const glm::dvec3& boxCenterMeters,
                                                      const glm::dvec3& boxHalfExtentsMeters) noexcept {
    const glm::dvec3 relative = boxCenterMeters - eyeMeters;
    for (const glm::dvec3& normal : frustum) {
        const double supportRadius = std::abs(normal.x) * boxHalfExtentsMeters.x +
                                     std::abs(normal.y) * boxHalfExtentsMeters.y +
                                     std::abs(normal.z) * boxHalfExtentsMeters.z;
        if (glm::dot(normal, relative) + supportRadius < 0.0) {
            return false;
        }
    }
    return true;
}

inline void computeRockFormationResidentTileBounds(double radiusMeters,
                                                   const engine::surfaceRockFormations::RockFormationTileMesh& tileMesh,
                                                   glm::dvec3& boxCenterMetersOut,
                                                   glm::dvec3& boxHalfExtentsMetersOut) noexcept {
    using namespace engine::surfaceRockFormations;
    const glm::dvec2 tileCenterChart = tileMesh.tileOriginChartMeters + glm::dvec2{0.5 * rockFormationTileSizeMeters};
    const double centerElevationMeters = 0.5 * (tileMesh.minimumElevationMeters + tileMesh.maximumElevationMeters);
    const double verticalHalfExtentMeters =
        std::max(1.0, 0.5 * (tileMesh.maximumElevationMeters - tileMesh.minimumElevationMeters) + 1.0);
    boxCenterMetersOut = engine::surfaceExplorer::projectSurfaceChart(tileCenterChart, radiusMeters) +
                         engine::surfaceExplorer::surfaceChartUp(tileCenterChart, radiusMeters) * centerElevationMeters;
    boxHalfExtentsMetersOut = {0.5 * rockFormationTileSizeMeters + 1.0, verticalHalfExtentMeters,
                               0.5 * rockFormationTileSizeMeters + 1.0};
}

[[nodiscard]] inline bool isRockFormationResidentTileInFrustum(
    const RockFormationFrustumPlanes& frustum, const glm::dvec3& eyeMeters, double radiusMeters,
    const engine::surfaceRockFormations::RockFormationTileMesh& tileMesh) noexcept {
    glm::dvec3 boxCenterMeters{};
    glm::dvec3 boxHalfExtentsMeters{};
    computeRockFormationResidentTileBounds(radiusMeters, tileMesh, boxCenterMeters, boxHalfExtentsMeters);
    return isRockFormationBoxInFrustum(frustum, eyeMeters, boxCenterMeters, boxHalfExtentsMeters);
}

} // namespace derivean::render::world
