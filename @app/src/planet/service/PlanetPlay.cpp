#include "planet/service/PlanetControl.hpp"

#include "sandbox-planet/constant/SandboxPlanetLayout.hpp"

namespace derivean::application {

PlanetControl::Result PlanetControl::play() {
    engine::planetRun::Configuration defaults{};
    auto started = start(defaults);
    if (started) {
        // Opening orbital viewpoint frames the sunlit hemisphere with natural surface and contours active by default.
        viewport_.view = engine::planetView::setViewSphericalAngles(viewport_.view, 0.55, 0.28);
        viewport_.view.zoom = 1.0;
        viewport_.view.layer = engine::planetView::Layer::natural;
        viewport_.view.showContours = true;
        viewport_.view.daylight = true;
    }
    return started;
}

PlanetControl::Result PlanetControl::playSandbox() {
    engine::planetRun::Configuration configuration{};
    configuration.seed = engine::sandboxPlanet::defaultSandboxPlanetSeed;
    configuration.surfaceRefinements = engine::sandboxPlanet::defaultSandboxSurfaceRefinements;
    configuration.stepCount = engine::sandboxPlanet::defaultSandboxStepCount;
    configuration.targetStep = engine::sandboxPlanet::defaultSandboxStepCount;
    configuration.potentialTemperatureKelvin = engine::sandboxPlanet::defaultSandboxMantlePotentialTemperatureKelvin;
    configuration.initializationMode = engine::planetRun::PlanetInitializationMode::SandboxShowcase;
    auto started = start(configuration);
    if (started) {
        // Opening orbital viewpoint frames the sunlit equatorial transition island and surrounding showcase islands.
        viewport_.view = engine::planetView::setViewSphericalAngles(viewport_.view, 0.0, 0.14);
        viewport_.view.zoom = 1.0;
        viewport_.view.layer = engine::planetView::Layer::natural;
        viewport_.view.showContours = true;
        viewport_.view.daylight = true;
    }
    return started;
}

} // namespace derivean::application
