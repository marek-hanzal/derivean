#include "surface-bolides/fn/ProjectBolideMapMarker.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "camera/fn/OrbitalGlobeConstants.hpp"
#include "camera/fn/OrbitalOrientationOperations.hpp"
#include "planet-view/fn/PlanetView.hpp"

#include <algorithm>
#include <cmath>
#include <glm/mat4x4.hpp>
#include <glm/vec3.hpp>
#include <glm/vec4.hpp>
#include <numbers>

namespace derivean::engine::surfaceBolides {

std::optional<ProjectedBolideMapMarker> projectBolideMapMarker(const core::Vector3Double& unitDirection,
                                                               double latitudeDegrees, double longitudeDegrees,
                                                               const planetView::View& view, double viewportWidthPixels,
                                                               double viewportHeightPixels) noexcept {
    if (!(viewportWidthPixels > 0.0) || !(viewportHeightPixels > 0.0)) {
        return std::nullopt;
    }
    const double aspectRatio = viewportWidthPixels / viewportHeightPixels;

    if (view.flatMap) {
        const auto clampedView = planetView::clampFlatMapView(view, aspectRatio);
        const glm::vec2 mapScale = camera::computeOrbitalFlatMapScale(static_cast<float>(aspectRatio),
                                                                      static_cast<float>(clampedView.flatZoom));
        constexpr double degreesPerRadian = 180.0 / std::numbers::pi;
        const double centerLongitudeDegrees = clampedView.flatCenterLongitudeRadians * degreesPerRadian;
        const double centerLatitudeDegrees = clampedView.flatCenterLatitudeRadians * degreesPerRadian;
        const double deltaLongitudeDegrees = std::remainder(longitudeDegrees - centerLongitudeDegrees, 360.0);
        const double deltaLatitudeDegrees = latitudeDegrees - centerLatitudeDegrees;
        const double clipHorizontal = (deltaLongitudeDegrees / 180.0) * static_cast<double>(mapScale.x);
        const double clipVertical = (deltaLatitudeDegrees / 90.0) * static_cast<double>(mapScale.y);
        const double normalizedHorizontal = 0.5 * (clipHorizontal + 1.0);
        const double normalizedVertical = 0.5 * (1.0 - clipVertical);
        if (normalizedHorizontal < 0.0 || normalizedHorizontal > 1.0 || normalizedVertical < 0.0 ||
            normalizedVertical > 1.0) {
            return std::nullopt;
        }
        return ProjectedBolideMapMarker{
            .screenHorizontalPixels = normalizedHorizontal * viewportWidthPixels,
            .screenVerticalPixels = normalizedVertical * viewportHeightPixels,
            .normalizedHorizontal = normalizedHorizontal,
            .normalizedVertical = normalizedVertical,
        };
    }

    const camera::CameraState cameraState = planetView::toCameraState(view);
    const glm::mat4 projectionMatrix = camera::computeReversedZProjectionMatrix(
        cameraState.verticalFieldOfViewRadians, static_cast<float>(aspectRatio),
        camera::orbitalGlobeNearPlaneDistanceUnits, camera::orbitalGlobeFarPlaneDistanceUnits);
    const glm::mat4 viewProjectionMatrix = projectionMatrix * camera::computeCameraViewMatrix(cameraState);
    const camera::OrbitalBasis basis = camera::computeOrbitalBasis(cameraState.orbitalOrientation);
    const double perspectiveLimbDot =
        static_cast<double>(camera::orbitalGlobeRenderRadius / std::max(cameraState.orbitalDistanceUnits, 1.0e-4f));
    const double minimumVisibleDot = std::max(0.08, perspectiveLimbDot + 0.06);
    const double facingDot = unitDirection.coordinateX * basis.backDirection.x +
                             unitDirection.coordinateY * basis.backDirection.y +
                             unitDirection.coordinateZ * basis.backDirection.z;
    if (facingDot <= minimumVisibleDot) {
        return std::nullopt;
    }

    const glm::vec3 worldPoint{
        static_cast<float>(unitDirection.coordinateX) * camera::orbitalGlobeRenderRadius,
        static_cast<float>(unitDirection.coordinateY) * camera::orbitalGlobeRenderRadius,
        static_cast<float>(unitDirection.coordinateZ) * camera::orbitalGlobeRenderRadius,
    };
    const glm::vec4 clip = viewProjectionMatrix * glm::vec4{worldPoint, 1.0f};
    if (!(clip.w > 1.0e-5f)) {
        return std::nullopt;
    }
    const double normalizedHorizontal = 0.5 * (static_cast<double>(clip.x / clip.w) + 1.0);
    const double normalizedVertical = 0.5 * (1.0 - static_cast<double>(clip.y / clip.w));
    if (normalizedHorizontal < 0.0 || normalizedHorizontal > 1.0 || normalizedVertical < 0.0 ||
        normalizedVertical > 1.0) {
        return std::nullopt;
    }
    return ProjectedBolideMapMarker{
        .screenHorizontalPixels = normalizedHorizontal * viewportWidthPixels,
        .screenVerticalPixels = normalizedVertical * viewportHeightPixels,
        .normalizedHorizontal = normalizedHorizontal,
        .normalizedVertical = normalizedVertical,
    };
}

} // namespace derivean::engine::surfaceBolides
