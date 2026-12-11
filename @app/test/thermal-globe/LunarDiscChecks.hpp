#pragma once

#include "camera/fn/CameraOperations.hpp"
#include "camera/schema/OrbitalDiagnosticOverlayMode.hpp"
#include "globe/constant/OrbitalGlobeRenderRadius.hpp"
#include "lunar-orbit/constant/LunarOrbitReference.hpp"
#include "lunar-orbit/schema/LunarOrbitState.hpp"
#include "planet-surface-astronomy/fn/KeepGlobeCameraOutsideMoon.hpp"
#include "space-sky/schema/SpaceSkyLayout.hpp"

#include <cmath>
#include <cstdio>
#include <glm/geometric.hpp>
#include <optional>

namespace derivean::application::test {

inline bool verifyGlobeCameraMoonClearance() {
    using namespace engine;
    constexpr double earthRadiusMeters = 6'371'000.0;
    constexpr double metersPerOrbitalUnit = earthRadiusMeters / globe::orbitalGlobeRenderRadius;
    simulation::astronomy::LunarOrbitState moon{};
    moon.earthCenteredPositionMeters = {42.0 * metersPerOrbitalUnit, 0.0, 0.0};
    camera::CameraState camera{};
    camera.orbitalAzimuthRadians = camera.orbitalElevationRadians = 0.0f;
    const auto cameraClearsMoon = [&](float distance) {
        camera.orbitalDistanceUnits = distance;
        keepGlobeCameraOutsideMoon(camera, moon, earthRadiusMeters);
        const double actualDistanceFromMoon =
            std::abs(engine::camera::computeActiveCameraPosition(camera).x * metersPerOrbitalUnit -
                     moon.earthCenteredPositionMeters.coordinateX);
        return actualDistanceFromMoon > simulation::astronomy::lunarMeanRadiusMeters &&
               camera.orbitalDistanceUnits >= globe::minimumOrbitalGlobeCameraDistanceUnits &&
               camera.orbitalDistanceUnits <= globe::maximumOrbitalGlobeCameraDistanceUnits;
    };
    const bool nearerSide = cameraClearsMoon(41.0f) && camera.orbitalDistanceUnits < 41.0f;
    const bool fartherSide = cameraClearsMoon(43.0f) && camera.orbitalDistanceUnits > 43.0f;
    const bool unaffected = cameraClearsMoon(50.0f) && camera.orbitalDistanceUnits == 50.0f;
    moon.earthCenteredPositionMeters.coordinateX = 64.0 * metersPerOrbitalUnit;
    const bool upperZoomLimit = cameraClearsMoon(65.0f) && camera.orbitalDistanceUnits < 64.0f;
    const bool passed = nearerSide && fartherSide && unaffected && upperZoomLimit;
    std::printf("[lunar-camera-clearance] %s\n", passed ? "PASS" : "FAIL");
    return passed;
}

bool verifyLunarDiscRendering(const engine::camera::CameraState& camera, render::world::SpaceSkyLayout layout,
                              const auto& renderFrame, const auto& lookAlong, const auto& directionalBrightness,
                              const auto& unmapPixels) {
    const glm::vec3 toMoon(layout.moonDirectionAndAngularRadius);
    const glm::vec3 north(layout.moonNorthDirectionAndFill);
    const glm::vec3 east = glm::normalize(glm::cross(north, -toMoon));
    const auto westRay = glm::normalize(toMoon - 0.015f * east);
    const auto eastRay = glm::normalize(toMoon + 0.015f * east);
    layout.moonNorthDirectionAndFill.w = 0.0f;

    const auto draw = [&](const engine::camera::CameraState& observer) {
        return renderFrame(observer, nullptr, false, std::nullopt,
                           engine::camera::OrbitalDiagnosticOverlayMode::NaturalSurface, &layout);
    };
    const auto measureLitSides = [&](glm::vec3 light, double& west, double& east) {
        layout.moonSunwardDirectionAndIrradianceScale = {light, 1.0f};
        if (!draw(camera)) {
            return false;
        }
        west = directionalBrightness(camera, westRay);
        east = directionalBrightness(camera, eastRay);
        unmapPixels();
        return true;
    };
    double newWest = 0.0, newEast = 0.0, fullWest = 0.0, fullEast = 0.0;
    double waxingWest = 0.0, waxingEast = 0.0, waningWest = 0.0, waningEast = 0.0;
    if (!measureLitSides(toMoon, newWest, newEast) || !measureLitSides(-toMoon, fullWest, fullEast) ||
        !measureLitSides(east, waxingWest, waxingEast) || !measureLitSides(-east, waningWest, waningEast)) {
        return false;
    }

    const auto alignedCamera = lookAlong(toMoon);
    layout.moonSunwardDirectionAndIrradianceScale = {-toMoon, 1.0f};
    const auto measureDepthOrder = [&](float distanceMeters, double& center) {
        layout.moonPrimeMeridianDirectionAndDistanceMeters.w = distanceMeters;
        if (!draw(alignedCamera)) {
            return false;
        }
        center = directionalBrightness(alignedCamera, toMoon);
        unmapPixels();
        return true;
    };
    double foreground = 0.0, behindGlobe = 0.0;
    if (!measureDepthOrder(4'000'000.0f, foreground) || !measureDepthOrder(40'000'000.0f, behindGlobe)) {
        return false;
    }
    // Compare each side to the same LROC texel under full light because the mare albedos differ.
    const bool phases = newWest <= 3.0 && newEast <= 3.0 && fullWest > 60.0 && fullEast > 60.0 && waxingWest <= 3.0 &&
                        waxingEast > 0.5 * fullEast && waningWest > 0.5 * fullWest && waningEast <= 3.0;
    const bool depth = foreground > behindGlobe + 35.0 && behindGlobe > 20.0;
    std::printf("[lunar-disc] %s | new %.0f/%.0f full %.0f/%.0f quarters %.0f/%.0f and %.0f/%.0f | foreground %.0f "
                "behind %.0f\n",
                phases && depth ? "PASS" : "FAIL", newWest, newEast, fullWest, fullEast, waxingWest, waxingEast,
                waningWest, waningEast, foreground, behindGlobe);
    return phases && depth;
}

} // namespace derivean::application::test
