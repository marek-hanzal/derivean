#include "planet-view/fn/PlanetView.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "camera/fn/OrbitalGlobeConstants.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::engine::planetView {
namespace {

constexpr double minimumOrbitZoom = camera::minimumOrbitalZoom;
constexpr double maximumOrbitZoom = camera::maximumOrbitalZoom;
constexpr double maximumFlatZoom = static_cast<double>(camera::maximumOrbitalFlatZoom);

void synchronizeDerivedSphericalAngles(View& view) noexcept {
    const camera::OrbitalBasis basis = camera::computeOrbitalBasis(view.orbitalOrientation);
    view.latitudeRadians = std::asin(std::clamp(basis.backDirection.y, -1.0, 1.0));
    if (std::hypot(basis.backDirection.x, basis.backDirection.z) > 1.0e-9) {
        view.longitudeRadians = std::atan2(basis.backDirection.z, basis.backDirection.x);
    }
}

} // namespace

camera::CameraState toCameraState(const View& view) noexcept {
    const double clampedZoom = std::clamp(view.zoom, minimumOrbitZoom, maximumOrbitZoom);
    const double globeRadiusUnits = static_cast<double>(camera::orbitalGlobeRenderRadius);
    const double defaultDistanceUnits = static_cast<double>(camera::defaultOrbitalDistanceUnits);
    const double altitudeBasedDistanceUnits =
        globeRadiusUnits + (defaultDistanceUnits - globeRadiusUnits) / clampedZoom;
    const double distanceUnits = std::clamp(
        altitudeBasedDistanceUnits, globeRadiusUnits * static_cast<double>(camera::minimumOrbitalDistanceMultiplier),
        static_cast<double>(camera::maximumOrbitalDistanceUnits));
    return camera::CameraState{
        .orbitalAzimuthRadians = view.longitudeRadians,
        .orbitalElevationRadians = static_cast<float>(view.latitudeRadians),
        .orbitalOrientation = camera::normalizeOrbitalOrientation(view.orbitalOrientation),
        .orbitalDistanceUnits = static_cast<float>(distanceUnits),
        .verticalFieldOfViewRadians = camera::defaultOrbitalVerticalFieldOfViewRadians,
        .orbitalFlatMapEnabled = view.flatMap,
        .orbitalFlatZoom = static_cast<float>(std::clamp(view.flatZoom, 1.0, maximumFlatZoom)),
        .orbitalFlatCenterLongitudeRadians = static_cast<float>(view.flatCenterLongitudeRadians),
        .orbitalFlatCenterLatitudeRadians = static_cast<float>(view.flatCenterLatitudeRadians),
        .orbitalDaylightEnabled = view.daylight,
    };
}

View setViewSphericalAngles(View view, double longitudeRadians, double latitudeRadians) noexcept {
    view.orbitalOrientation = camera::orbitalOrientationFromSpherical(longitudeRadians, latitudeRadians);
    synchronizeDerivedSphericalAngles(view);
    return view;
}

View resetViewCamera(View view) noexcept {
    view.orbitalOrientation = camera::OrbitalOrientation{};
    view.longitudeRadians = 0.0;
    view.latitudeRadians = 0.0;
    view.zoom = 1.0;
    view.flatZoom = 1.0;
    view.flatCenterLongitudeRadians = 0.0;
    view.flatCenterLatitudeRadians = 0.0;
    return view;
}

View clampFlatMapView(View view, double aspectRatio) noexcept {
    view.flatZoom = std::clamp(view.flatZoom, 1.0, maximumFlatZoom);
    view.flatCenterLongitudeRadians = std::remainder(view.flatCenterLongitudeRadians, 2.0 * std::numbers::pi);
    const glm::vec2 projectionScale =
        camera::computeOrbitalFlatMapScale(static_cast<float>(aspectRatio), static_cast<float>(view.flatZoom));
    view.flatCenterLatitudeRadians = static_cast<double>(camera::clampOrbitalFlatMapCenterLatitude(
        static_cast<float>(view.flatCenterLatitudeRadians), projectionScale.y));
    return view;
}

View panFlatMapView(View view, double aspectRatio, double horizontalClipDelta, double verticalClipDelta) noexcept {
    view.flatZoom = std::clamp(view.flatZoom, 1.0, maximumFlatZoom);
    const glm::vec2 projectionScale =
        camera::computeOrbitalFlatMapScale(static_cast<float>(aspectRatio), static_cast<float>(view.flatZoom));
    const double longitudeMotionRadians =
        (horizontalClipDelta / static_cast<double>(std::max(projectionScale.x, 1.0e-5f))) * std::numbers::pi;
    const double latitudeMotionRadians =
        (verticalClipDelta / static_cast<double>(std::max(projectionScale.y, 1.0e-5f))) * (std::numbers::pi * 0.5);
    view.flatCenterLongitudeRadians =
        std::remainder(view.flatCenterLongitudeRadians - longitudeMotionRadians, 2.0 * std::numbers::pi);
    view.flatCenterLatitudeRadians = static_cast<double>(camera::clampOrbitalFlatMapCenterLatitude(
        static_cast<float>(view.flatCenterLatitudeRadians - latitudeMotionRadians), projectionScale.y));
    return view;
}

View rotateView(View view, double deltaHorizontalRadians, double deltaVerticalRadians, double aspectRatio) noexcept {
    if (view.flatMap) {
        const double scale = 1.0 / std::clamp(view.flatZoom, 1.0, maximumFlatZoom);
        view.flatCenterLongitudeRadians =
            std::remainder(view.flatCenterLongitudeRadians + deltaHorizontalRadians * scale, 2.0 * std::numbers::pi);
        view.flatCenterLatitudeRadians += deltaVerticalRadians * scale;
        return clampFlatMapView(view, aspectRatio);
    }
    view.orbitalOrientation =
        camera::rotateOrbitalTrackball(view.orbitalOrientation, deltaHorizontalRadians, deltaVerticalRadians);
    synchronizeDerivedSphericalAngles(view);
    return view;
}

View zoomView(View view, double factor, double aspectRatio) noexcept {
    if (!(factor > 0.0) || !std::isfinite(factor)) {
        return view;
    }
    if (view.flatMap) {
        view.flatZoom = std::clamp(view.flatZoom * factor, 1.0, maximumFlatZoom);
        return clampFlatMapView(view, aspectRatio);
    }
    view.zoom = std::clamp(view.zoom * factor, minimumOrbitZoom, maximumOrbitZoom);
    return view;
}

} // namespace derivean::engine::planetView
