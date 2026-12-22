#pragma once

#include "astronomy/fn/MakeInitialOrbitConfiguration.hpp"
#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "astronomy/schema/PlanetEarthshineState.hpp"
#include "astronomy/schema/PlanetSkyAstronomyState.hpp"
#include "astronomy/schema/PlanetaryOrbitConfiguration.hpp"
#include "camera/fn/CameraOperations.hpp"
#include "camera/fn/OrbitalGlobeConstants.hpp"
#include "lunar-eclipse/fn/EvaluateLunarEclipse.hpp"
#include "lunar-observation/fn/ObserveMoon.hpp"
#include "math/schema/Vector3Double.hpp"
#include "planet-view/fn/PlanetView.hpp"
#include "planet/schema/PlanetSurfaceFrame.hpp"
#include "sample-time/schema/SampleTime.hpp"
#include "solar-eclipse/fn/ObserveSolarEclipse.hpp"
#include "space-sky/fn/BuildPlanetSpaceSkyLayout.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::application {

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
    const engine::surfaceExplorer::SurfaceExplorer& explorer, const glm::dvec3& eyeMeters,
    double planetRadiusMeters) noexcept {
    const glm::dvec3 worldEyeMeters = engine::surfaceExplorer::surfaceDirectionToWorld(
        explorer, eyeMeters + glm::dvec3{0.0, planetRadiusMeters, 0.0});
    return {worldEyeMeters.x, worldEyeMeters.y, worldEyeMeters.z};
}

[[nodiscard]] inline render::world::SpaceSkyLayout evaluatePlanetSpaceSkyLayout(
    const simulation::time::SampleTime& sampleTime, const engine::planetView::View& view,
    const PlanetSurfaceFrame& surface, double planetRadiusMeters, std::uint64_t astronomySeed,
    const simulation::astronomy::PlanetEarthshineState& planetEarthshine = {},
    simulation::astronomy::PlanetaryOrbitConfiguration orbitConfiguration =
        simulation::astronomy::makeInitialOrbitConfiguration()) noexcept {
    const auto sky = evaluatePlanetSkyAstronomy(sampleTime, surface.active, surface.localElapsedSeconds, astronomySeed,
                                                orbitConfiguration);
    simulation::math::Vector3Double observerPositionMeters{};
    if (surface.active && !surface.mapOverlayOpen) {
        const auto surfaceView = engine::surfaceExplorer::readSurfaceExplorerView(surface.explorer, planetRadiusMeters,
                                                                                  surface.relief.get());
        observerPositionMeters =
            computeSurfaceObserverPositionMeters(surface.explorer, surfaceView.eyeMeters, planetRadiusMeters);
    } else {
        const auto cameraState = engine::planetView::toCameraState(view);
        const glm::dvec3 cameraRenderPosition = glm::dvec3(engine::camera::computeActiveCameraPosition(cameraState));
        const double metersPerRenderUnit =
            planetRadiusMeters / static_cast<double>(engine::camera::orbitalGlobeRenderRadius);
        observerPositionMeters = {
            cameraRenderPosition.x * metersPerRenderUnit,
            cameraRenderPosition.y * metersPerRenderUnit,
            cameraRenderPosition.z * metersPerRenderUnit,
        };
    }
    const auto moonObservation = simulation::astronomy::observeMoon(sky, observerPositionMeters);
    const auto solarEclipse =
        simulation::astronomy::observeSolarEclipse(sky, observerPositionMeters, planetRadiusMeters);
    const auto lunarEclipse = simulation::astronomy::evaluateLunarEclipse(sky, planetRadiusMeters);
    return render::world::buildPlanetSpaceSkyLayout(sky, moonObservation, solarEclipse, lunarEclipse,
                                                    planetRadiusMeters, planetEarthshine);
}

} // namespace derivean::application
