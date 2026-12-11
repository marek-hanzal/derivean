#pragma once

#include "SurfaceVoxelGridProbe.hpp"
#include "eclipse/CenteredSolarShadow.hpp"
#include "space-sky/schema/SpaceSkyLayout.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

#include <cmath>
#include <cstdio>
#include <glm/geometric.hpp>
#include <optional>

namespace derivean::application::test {

template <typename SampleFrame>
[[nodiscard]] bool verifySurfaceWallIllumination(const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                                 const engine::surfaceExplorer::SurfaceRelief& terrain,
                                                 double radiusMeters, render::world::SpaceSkyLayout& skyLayout,
                                                 SurfaceVoxelGridProbe& wallProbe, const SampleFrame& sampleFrame) {
    const auto originalSky = skyLayout;
    const auto sampleWallAtSolarElevation = [&](double verticalDirection) {
        const auto sun = glm::normalize(-explorer.east + verticalDirection * explorer.up);
        skyLayout.sunDirectionAndIrradianceScale = glm::vec4(glm::vec3(sun), 1.0f);
        return sampleFrame(&terrain, std::nullopt, false, &wallProbe) ? wallProbe.brightness[2] : -1;
    };
    const int dayWall = sampleWallAtSolarElevation(1.0);
    const int nightWall = sampleWallAtSolarElevation(-1.0);
    const glm::vec3 wallPosition(engine::surfaceExplorer::surfaceDirectionToWorld(
        explorer, wallProbe.pointsMeters[2] / radiusMeters + glm::dvec3{0.0, 1.0, 0.0}));
    const glm::vec3 sunDirection(glm::normalize(-explorer.east + explorer.up));
    skyLayout.eclipseGeometry = centerSolarShadowOn(wallPosition, sunDirection);
    skyLayout.solarDiscAndEclipseModes.w = 1.0f;
    const int eclipsedWall = sampleWallAtSolarElevation(1.0);
    skyLayout = originalSky;
    const bool planetBlocksSun = nightWall >= 0 && dayWall > nightWall + 20;
    std::printf("[planet-surface-horizon] Wall in daylight %d, Sun below the horizon %d (%s).\n", dayWall, nightWall,
                planetBlocksSun ? "PASS" : "FAIL");
    if (!planetBlocksSun) {
        return false;
    }
    const bool eclipseBlocksSun = eclipsedWall >= 0 && std::abs(eclipsedWall - nightWall) <= 1;
    std::printf("[planet-surface-eclipse] Wall daylight %d, eclipse %d, night %d (%s).\n", dayWall, eclipsedWall,
                nightWall, eclipseBlocksSun ? "PASS" : "FAIL");
    if (!eclipseBlocksSun) {
        return false;
    }

    constexpr double sunriseAltitude = 0.001;
    const glm::vec3 sunriseDirection(glm::normalize(-explorer.east + std::tan(sunriseAltitude) * explorer.up));
    skyLayout.eclipseGeometry = centerSolarShadowOn(wallPosition, sunriseDirection);
    skyLayout.solarDiscAndEclipseModes.w = 0.0f;
    const int clearSunrise = sampleWallAtSolarElevation(std::tan(sunriseAltitude));
    skyLayout.solarDiscAndEclipseModes.w = 1.0f;
    const auto sampleHorizonOccultation = [&](double lunarAltitude) {
        const auto lunarDirection = glm::normalize(-explorer.east + std::tan(lunarAltitude) * explorer.up);
        const float moonRadius = skyLayout.eclipseGeometry.moonCenterAndRadius.w;
        const float moonDistance = moonRadius / std::sin(0.00452f);
        skyLayout.eclipseGeometry.moonCenterAndRadius = {wallPosition + glm::vec3(lunarDirection) * moonDistance,
                                                         moonRadius};
        return sampleWallAtSolarElevation(std::tan(sunriseAltitude));
    };
    const int hiddenOccultation = sampleHorizonOccultation(-0.00472);
    const int visibleOccultation = sampleHorizonOccultation(0.0030);
    const auto sampleHorizonDiscWall = [&](double solarAltitudeRadians) {
        const glm::vec3 direction(glm::normalize(-explorer.east + std::tan(solarAltitudeRadians) * explorer.up));
        skyLayout.eclipseGeometry = centerSolarShadowOn(wallPosition, direction);
        skyLayout.solarDiscAndEclipseModes.w = 0.0f;
        return sampleWallAtSolarElevation(std::tan(solarAltitudeRadians));
    };
    const int justAboveHorizonWall = sampleHorizonDiscWall(0.0001);
    const int justBelowHorizonWall = sampleHorizonDiscWall(-0.0001);
    const int strictlyBelowDiscHorizonWall = sampleHorizonDiscWall(-0.006);
    skyLayout = originalSky;
    const bool smoothHorizonDiscTransition = justAboveHorizonWall > nightWall + 10 &&
                                             justBelowHorizonWall > nightWall + 10 &&
                                             std::abs(justAboveHorizonWall - justBelowHorizonWall) <= 6 &&
                                             std::abs(strictlyBelowDiscHorizonWall - nightWall) <= 1;
    const bool clipsOccultation = hiddenOccultation >= 0 && std::abs(clearSunrise - hiddenOccultation) <= 1 &&
                                  visibleOccultation >= 0 && visibleOccultation < clearSunrise - 15 &&
                                  smoothHorizonDiscTransition;
    std::printf("[planet-surface-eclipse-horizon] Wall clear %d, hidden overlap %d, visible overlap %d, "
                "horizon +/-0.0001/-0.006 rad %d/%d/%d (%s).\n",
                clearSunrise, hiddenOccultation, visibleOccultation, justAboveHorizonWall, justBelowHorizonWall,
                strictlyBelowDiscHorizonWall, clipsOccultation ? "PASS" : "FAIL");
    if (!clipsOccultation) {
        return false;
    }
    return true;
}

} // namespace derivean::application::test
