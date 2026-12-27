#pragma once

#include "astronomy/fn/MakeInitialOrbitConfiguration.hpp"
#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "astronomy/schema/PlanetaryOrbitConfiguration.hpp"
#include "camera/fn/CameraOperations.hpp"
#include "camera/fn/OrbitalGlobeConstants.hpp"
#include "lunar-eclipse/fn/EvaluateLunarEclipse.hpp"
#include "lunar-observation/fn/ObserveMoon.hpp"
#include "planet-view/fn/PlanetView.hpp"
#include "sample-time/schema/SampleTime.hpp"
#include "solar-eclipse/fn/ObserveSolarEclipse.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "surface-session/schema/PlanetSkyObservation.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceSession {

[[nodiscard]] inline simulation::astronomy::PlanetSkyAstronomyState evaluatePlanetSkyAstronomy(
    const simulation::time::SampleTime& sampleTime, bool surfaceActive, double localElapsedSeconds,
    std::uint64_t astronomySeed,
    simulation::astronomy::PlanetaryOrbitConfiguration orbitConfiguration =
        simulation::astronomy::makeInitialOrbitConfiguration()) noexcept {
    orbitConfiguration.astronomySeed = astronomySeed;
    auto simulationClock = sampleTime.elapsedSeconds.toSimulationClock();
    if (surfaceActive && localElapsedSeconds > 0.0) {
        simulationClock = simulation::time::advanceSimulationClock(simulationClock, localElapsedSeconds);
    }
    return simulation::astronomy::evaluatePlanetSkyAstronomy(orbitConfiguration, simulationClock);
}

[[nodiscard]] inline simulation::math::Vector3Double computeSurfaceObserverPositionMeters(
    const surfaceExplorer::SurfaceExplorer& explorer, const glm::dvec3& eyeMeters, double planetRadiusMeters) noexcept {
    const glm::dvec3 worldEyeMeters =
        surfaceExplorer::surfaceDirectionToWorld(explorer, eyeMeters + glm::dvec3{0.0, planetRadiusMeters, 0.0});
    return {worldEyeMeters.x, worldEyeMeters.y, worldEyeMeters.z};
}

[[nodiscard]] inline PlanetSkyObservation evaluatePlanetSkyObservation(
    const simulation::time::SampleTime& sampleTime, const planetView::View& view, bool surfaceActive,
    bool surfaceMapOverlayOpen, double localElapsedSeconds, const surfaceExplorer::SurfaceExplorer& explorer,
    const surfaceExplorer::SurfaceRelief* relief, double planetRadiusMeters, std::uint64_t astronomySeed,
    simulation::astronomy::PlanetaryOrbitConfiguration orbitConfiguration =
        simulation::astronomy::makeInitialOrbitConfiguration()) noexcept {
    PlanetSkyObservation observation{};
    observation.sky =
        evaluatePlanetSkyAstronomy(sampleTime, surfaceActive, localElapsedSeconds, astronomySeed, orbitConfiguration);
    if (surfaceActive && !surfaceMapOverlayOpen) {
        const auto surfaceView = surfaceExplorer::readSurfaceExplorerView(explorer, planetRadiusMeters, relief);
        observation.observerPositionMeters =
            computeSurfaceObserverPositionMeters(explorer, surfaceView.eyeMeters, planetRadiusMeters);
    } else {
        const auto cameraState = planetView::toCameraState(view);
        const glm::dvec3 cameraRenderPosition = glm::dvec3(camera::computeActiveCameraPosition(cameraState));
        const double metersPerRenderUnit = planetRadiusMeters / static_cast<double>(camera::orbitalGlobeRenderRadius);
        observation.observerPositionMeters = {
            cameraRenderPosition.x * metersPerRenderUnit,
            cameraRenderPosition.y * metersPerRenderUnit,
            cameraRenderPosition.z * metersPerRenderUnit,
        };
    }
    observation.moonObservation =
        simulation::astronomy::observeMoon(observation.sky, observation.observerPositionMeters);
    observation.solarEclipse = simulation::astronomy::observeSolarEclipse(
        observation.sky, observation.observerPositionMeters, planetRadiusMeters);
    observation.lunarEclipse = simulation::astronomy::evaluateLunarEclipse(observation.sky, planetRadiusMeters);
    return observation;
}

} // namespace derivean::engine::surfaceSession
