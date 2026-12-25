#pragma once

#include "camera/fn/OrbitalGlobeConstants.hpp"
#include "camera/fn/OrbitalOrientationOperations.hpp"
#include "planet-view/fn/PlanetView.hpp"
#include "planet-view/fn/ProjectPlanetMapMarker.hpp"

#include <array>
#include <cmath>
#include <cstdio>
#include <numbers>

namespace derivean::engine::test {

[[nodiscard]] inline bool verifyPlanetViewDefaultsDeepZoomAndMarkers() {
    using namespace derivean::engine::camera;
    using namespace derivean::engine::planetView;

    // 1. Default view uses Natural surface with topographic contours ON and bit-exact default zoom = 1.0 distance.
    const View defaultView{};
    if (defaultView.layer != Layer::natural || !defaultView.showContours || defaultView.showGrid ||
        !defaultView.daylight) {
        std::fprintf(stderr,
                     "[camera-test] Default View contract failed (expected Layer::natural, showContours=true).\n");
        return false;
    }
    const CameraState defaultCamera = toCameraState(defaultView);
    if (defaultCamera.orbitalDistanceUnits != defaultOrbitalDistanceUnits ||
        computeOrbitalNearPlaneDistanceUnits(defaultCamera.orbitalDistanceUnits) !=
            orbitalGlobeNearPlaneDistanceUnits) {
        std::fprintf(stderr, "[camera-test] Default zoom=1.0 distance or near plane is not bit-exact.\n");
        return false;
    }

    // 2. Altitude-based orbital zoom curve down to zoom = 4096.0 (~8.7 km altitude) and floor at 1.0012 R (~7.6 km).
    constexpr std::array<double, 7U> orbitalZoomLevels{0.35, 1.0, 2.0, 10.0, 100.0, 1000.0, 4096.0};
    float previousDistanceUnits = maximumOrbitalDistanceUnits + 1.0f;
    double previousDragRadiansPerPixel = 1.0;
    const double radiusUnits = static_cast<double>(orbitalGlobeRenderRadius);
    const double defaultAltitudeUnits = static_cast<double>(defaultOrbitalDistanceUnits) - radiusUnits;
    for (const double zoomLevel : orbitalZoomLevels) {
        View zoomedView = defaultView;
        zoomedView.zoom = zoomLevel;
        const CameraState state = toCameraState(zoomedView);
        const float expectedDistanceUnits = static_cast<float>(radiusUnits + defaultAltitudeUnits / zoomLevel);
        const float altitudeUnits = state.orbitalDistanceUnits - orbitalGlobeRenderRadius;
        const float nearPlaneUnits = computeOrbitalNearPlaneDistanceUnits(state.orbitalDistanceUnits);
        const double dragRate = computeOrbitalGlobeDragRadiansPerPixel(state.orbitalDistanceUnits,
                                                                       state.verticalFieldOfViewRadians, 1920, 1080);
        const bool dragRateDecreasedProperly =
            zoomLevel >= 2.0 ? (dragRate < previousDragRadiansPerPixel) : (dragRate <= previousDragRadiansPerPixel);
        if (std::abs(state.orbitalDistanceUnits - expectedDistanceUnits) > 1.0e-4f ||
            !(state.orbitalDistanceUnits < previousDistanceUnits) || !(altitudeUnits > 0.0f) ||
            !(nearPlaneUnits >= 1.0e-4f && nearPlaneUnits < altitudeUnits) ||
            !(dragRate > 1.0e-7 && dragRateDecreasedProperly)) {
            std::fprintf(stderr,
                         "[camera-test] Orbital zoom=%.2f failed: distance=%.6f altitude=%.6f nearPlane=%.6f "
                         "dragRate=%.9f\n",
                         zoomLevel, state.orbitalDistanceUnits, altitudeUnits, nearPlaneUnits, dragRate);
            return false;
        }
        previousDistanceUnits = state.orbitalDistanceUnits;
        previousDragRadiansPerPixel = dragRate;
    }
    const float minimumFloorDistanceUnits = orbitalGlobeRenderRadius * minimumOrbitalDistanceMultiplier;
    const float minimumFloorAltitudeUnits = minimumFloorDistanceUnits - orbitalGlobeRenderRadius;
    const float minimumFloorNearPlaneUnits = computeOrbitalNearPlaneDistanceUnits(minimumFloorDistanceUnits);
    if (std::abs(minimumOrbitalDistanceMultiplier - 1.0012f) > 1.0e-6f ||
        !(minimumFloorNearPlaneUnits >= 1.0e-4f && minimumFloorNearPlaneUnits < minimumFloorAltitudeUnits)) {
        std::fprintf(stderr, "[camera-test] Minimum orbital floor near plane invalid: altitude=%.6f nearPlane=%.6f\n",
                     minimumFloorAltitudeUnits, minimumFloorNearPlaneUnits);
        return false;
    }
    const View clampedHighOrbit = zoomView(defaultView, 10000.0);
    const View clampedLowOrbit = zoomView(defaultView, 1.0e-4);
    if (std::abs(clampedHighOrbit.zoom - maximumOrbitalZoom) > 1.0e-9 ||
        std::abs(clampedLowOrbit.zoom - minimumOrbitalZoom) > 1.0e-9) {
        std::fprintf(stderr, "[camera-test] Orbital zoomView clamp failed: high=%.3f low=%.3f\n", clampedHighOrbit.zoom,
                     clampedLowOrbit.zoom);
        return false;
    }

    // 3. Smooth deep flat-map zoom up to flatZoom = 1024.0 with exact 2:1 scale and stable clamping/panning.
    View flatView = defaultView;
    flatView.flatMap = true;
    const View deepFlatView = zoomView(flatView, 2048.0, 16.0 / 9.0);
    const CameraState deepFlatCamera = toCameraState(deepFlatView);
    const glm::vec2 deepFlatScale = computeOrbitalFlatMapScale(16.0f / 9.0f, deepFlatCamera.orbitalFlatZoom);
    const float deepAspectProduct = (deepFlatScale.x / deepFlatScale.y) * (16.0f / 9.0f);
    const View pannedDeepFlat = panFlatMapView(deepFlatView, 16.0 / 9.0, 0.25, -0.25);
    if (std::abs(deepFlatView.flatZoom - static_cast<double>(maximumOrbitalFlatZoom)) > 1.0e-9 ||
        deepFlatCamera.orbitalFlatZoom != maximumOrbitalFlatZoom ||
        deepFlatScale.x < maximumOrbitalFlatZoom - 1.0e-3f || deepFlatScale.y < maximumOrbitalFlatZoom - 1.0e-3f ||
        std::abs(deepAspectProduct - 2.0f) > 1.0e-3f ||
        std::abs(pannedDeepFlat.flatZoom - static_cast<double>(maximumOrbitalFlatZoom)) > 1.0e-9 ||
        !std::isfinite(pannedDeepFlat.flatCenterLongitudeRadians) ||
        !std::isfinite(pannedDeepFlat.flatCenterLatitudeRadians)) {
        std::fprintf(stderr, "[camera-test] Deep flat map zoom/scale/pan failed at flatZoom=%.1f.\n",
                     deepFlatView.flatZoom);
        return false;
    }

    // 4. Close-zoom POI marker projection must remain visible when R / distance > 0.92 (up to zoom = 4096.0).
    for (const double closeZoom : {100.0, 1000.0, 4096.0}) {
        View closeView = resetViewCamera(defaultView);
        closeView.zoom = closeZoom;
        const PlanetMapMarkerProjectionContext context =
            buildPlanetMapMarkerProjectionContext(closeView, 1920.0, 1080.0, 0.08, 0.08);
        if (!context.valid || !(context.minimumVisibleDotProduct < 1.0)) {
            std::fprintf(stderr,
                         "[camera-test] Close-zoom marker context invalid at zoom=%.1f (minimumDotProduct=%.6f).\n",
                         closeZoom, context.minimumVisibleDotProduct);
            return false;
        }
        const auto centerMarker =
            projectPlanetMapMarkerWithContext(context, core::Vector3Double{1.0, 0.0, 0.0}, 0.0, 0.0);
        const OrbitalBasis basis = computeOrbitalBasis(closeView.orbitalOrientation);
        const double altitudeRatio =
            (static_cast<double>(toCameraState(closeView).orbitalDistanceUnits) - radiusUnits) / radiusUnits;
        const double smallOffsetRadians = 0.05 * altitudeRatio;
        const glm::dvec3 offsetDirection = glm::normalize(
            basis.backDirection + basis.rightDirection * smallOffsetRadians + basis.upDirection * smallOffsetRadians);
        const auto offsetMarker = projectPlanetMapMarkerWithContext(
            context, core::Vector3Double{offsetDirection.x, offsetDirection.y, offsetDirection.z}, 0.0, 0.0);
        const auto backSideMarker =
            projectPlanetMapMarkerWithContext(context, core::Vector3Double{-1.0, 0.0, 0.0}, 0.0, 180.0);
        if (!centerMarker.has_value() || std::abs(centerMarker->normalizedHorizontal - 0.5) > 1.0e-3 ||
            std::abs(centerMarker->normalizedVertical - 0.5) > 1.0e-3 || !offsetMarker.has_value() ||
            !(offsetMarker->normalizedHorizontal > 0.5 && offsetMarker->normalizedVertical < 0.5) ||
            backSideMarker.has_value()) {
            std::fprintf(stderr, "[camera-test] Close-zoom marker projection failed at zoom=%.1f.\n", closeZoom);
            return false;
        }
    }

    // Deep flat-map marker projection at flatZoom = 1024.0 centers accurately.
    const PlanetMapMarkerProjectionContext deepFlatContext =
        buildPlanetMapMarkerProjectionContext(deepFlatView, 1920.0, 1080.0, 0.08, 0.08);
    const auto flatCenterMarker =
        projectPlanetMapMarkerWithContext(deepFlatContext, core::Vector3Double{1.0, 0.0, 0.0}, 0.0, 0.0);
    if (!flatCenterMarker.has_value() || std::abs(flatCenterMarker->normalizedHorizontal - 0.5) > 1.0e-4 ||
        std::abs(flatCenterMarker->normalizedVertical - 0.5) > 1.0e-4) {
        std::fprintf(stderr, "[camera-test] Deep flat-map marker projection failed.\n");
        return false;
    }

    return true;
}

} // namespace derivean::engine::test
