#include "planet-view/fn/ProjectPlanetMapMarker.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "camera/fn/OrbitalGlobeConstants.hpp"
#include "camera/fn/OrbitalOrientationOperations.hpp"
#include "planet-view/fn/PlanetView.hpp"

#include <algorithm>
#include <cmath>
#include <glm/vec4.hpp>
#include <numbers>

namespace derivean::engine::planetView {

PlanetMapMarkerProjectionContext buildPlanetMapMarkerProjectionContext(
    const View& view, double viewportWidthPixels, double viewportHeightPixels, double minimumHemisphereDotProduct,
    double perspectiveLimbMarginDotProduct) noexcept {
    PlanetMapMarkerProjectionContext context{};
    if (!std::isfinite(viewportWidthPixels) || !std::isfinite(viewportHeightPixels) || !(viewportWidthPixels > 0.0) ||
        !(viewportHeightPixels > 0.0)) {
        return context;
    }
    context.valid = true;
    context.flatMap = view.flatMap;
    context.viewportWidthPixels = viewportWidthPixels;
    context.viewportHeightPixels = viewportHeightPixels;

    const double aspectRatio = viewportWidthPixels / viewportHeightPixels;
    if (view.flatMap) {
        const View clampedView = clampFlatMapView(view, aspectRatio);
        context.flatMapScale = camera::computeOrbitalFlatMapScale(static_cast<float>(aspectRatio),
                                                                  static_cast<float>(clampedView.flatZoom));
        constexpr double degreesPerRadian = 180.0 / std::numbers::pi;
        context.flatCenterLongitudeDegrees = clampedView.flatCenterLongitudeRadians * degreesPerRadian;
        context.flatCenterLatitudeDegrees = clampedView.flatCenterLatitudeRadians * degreesPerRadian;
        return context;
    }

    const camera::CameraState cameraState = toCameraState(view);
    const float nearPlaneDistanceUnits = camera::computeOrbitalNearPlaneDistanceUnits(cameraState.orbitalDistanceUnits);
    const glm::mat4 projectionMatrix = camera::computeReversedZProjectionMatrix(
        cameraState.verticalFieldOfViewRadians, static_cast<float>(aspectRatio), nearPlaneDistanceUnits,
        camera::orbitalGlobeFarPlaneDistanceUnits);
    context.orbitalViewProjectionMatrix = projectionMatrix * camera::computeCameraViewMatrix(cameraState);
    context.orbitalBackDirection = camera::computeOrbitalBasis(cameraState.orbitalOrientation).backDirection;
    const double perspectiveLimbDot =
        static_cast<double>(camera::orbitalGlobeRenderRadius / std::max(cameraState.orbitalDistanceUnits, 1.0e-4f));
    const double scaledLimbMarginDotProduct =
        std::min(perspectiveLimbMarginDotProduct, 0.15 * std::max(0.0, 1.0 - perspectiveLimbDot));
    context.minimumVisibleDotProduct =
        std::max(minimumHemisphereDotProduct, perspectiveLimbDot + scaledLimbMarginDotProduct);
    return context;
}

std::optional<ProjectedPlanetMapMarker> projectPlanetMapMarkerWithContext(
    const PlanetMapMarkerProjectionContext& context, const core::Vector3Double& unitDirection, double latitudeDegrees,
    double longitudeDegrees) noexcept {
    if (!context.valid) {
        return std::nullopt;
    }
    double normalizedHorizontal = 0.0;
    double normalizedVertical = 0.0;
    if (context.flatMap) {
        const double deltaLongitudeDegrees =
            std::remainder(longitudeDegrees - context.flatCenterLongitudeDegrees, 360.0);
        const double deltaLatitudeDegrees = latitudeDegrees - context.flatCenterLatitudeDegrees;
        const double clipHorizontal = (deltaLongitudeDegrees / 180.0) * static_cast<double>(context.flatMapScale.x);
        const double clipVertical = (deltaLatitudeDegrees / 90.0) * static_cast<double>(context.flatMapScale.y);
        normalizedHorizontal = 0.5 * (clipHorizontal + 1.0);
        normalizedVertical = 0.5 * (1.0 - clipVertical);
    } else {
        const double facingDot = unitDirection.coordinateX * context.orbitalBackDirection.x +
                                 unitDirection.coordinateY * context.orbitalBackDirection.y +
                                 unitDirection.coordinateZ * context.orbitalBackDirection.z;
        if (facingDot <= context.minimumVisibleDotProduct) {
            return std::nullopt;
        }
        const glm::vec3 worldPoint{
            static_cast<float>(unitDirection.coordinateX) * camera::orbitalGlobeRenderRadius,
            static_cast<float>(unitDirection.coordinateY) * camera::orbitalGlobeRenderRadius,
            static_cast<float>(unitDirection.coordinateZ) * camera::orbitalGlobeRenderRadius,
        };
        const glm::vec4 clip = context.orbitalViewProjectionMatrix * glm::vec4{worldPoint, 1.0f};
        if (!(clip.w > 1.0e-5f)) {
            return std::nullopt;
        }
        normalizedHorizontal = 0.5 * (static_cast<double>(clip.x / clip.w) + 1.0);
        normalizedVertical = 0.5 * (1.0 - static_cast<double>(clip.y / clip.w));
    }
    if (!(normalizedHorizontal >= 0.0 && normalizedHorizontal <= 1.0 && normalizedVertical >= 0.0 &&
          normalizedVertical <= 1.0)) {
        return std::nullopt;
    }
    return ProjectedPlanetMapMarker{
        .screenHorizontalPixels = normalizedHorizontal * context.viewportWidthPixels,
        .screenVerticalPixels = normalizedVertical * context.viewportHeightPixels,
        .normalizedHorizontal = normalizedHorizontal,
        .normalizedVertical = normalizedVertical,
    };
}

} // namespace derivean::engine::planetView
