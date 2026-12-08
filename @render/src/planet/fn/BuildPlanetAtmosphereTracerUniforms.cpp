#include "planet/fn/BuildPlanetAtmosphereTracerUniforms.hpp"

#include <algorithm>

namespace derivean::render::simulation {

PlanetAtmosphereTracerUniforms buildPlanetAtmosphereTracerUniforms(
    const derivean::simulation::planet::PlanetConfiguration& planetConfiguration,
    const derivean::simulation::pipeline::SimulationPlanToggleState& activeProcessToggles
) noexcept {
    PlanetAtmosphereTracerUniforms uniforms{};
    const auto& atmosphereConfiguration = planetConfiguration.atmosphereConfiguration;
    const bool tracerEnabled =
        activeProcessToggles.enablePlanetaryAtmosphere &&
        activeProcessToggles.enableAtmosphericTracerTransport;

    uniforms.tracerFlagsAndTimescales = glm::vec4{
        tracerEnabled ? 1.0f : 0.0f,
        static_cast<float>(std::max(atmosphereConfiguration.lowerLayerTracerSedimentationTimescaleSeconds, 0.0)),
        static_cast<float>(std::max(atmosphereConfiguration.upperLayerTracerRemovalTimescaleSeconds, 0.0)),
        (tracerEnabled && atmosphereConfiguration.enableVerticalTracerExchange) ? 1.0f : 0.0f,
    };
    uniforms.tracerOpticsAndBounds = glm::vec4{
        static_cast<float>(std::max(
            atmosphereConfiguration.lowerLayerTracerShortwaveExtinctionCrossSectionSquareMetersPerKilogram, 0.0
        )),
        static_cast<float>(std::max(
            atmosphereConfiguration.upperLayerTracerShortwaveExtinctionCrossSectionSquareMetersPerKilogram, 0.0
        )),
        static_cast<float>(std::max(
            atmosphereConfiguration.minimumTracerMassRegularizationKilogramsPerSquareMeter, 1.0e-18
        )),
        static_cast<float>(std::max(atmosphereConfiguration.maximumTracerOpticalDepth, 0.0)),
    };
    return uniforms;
}

} // namespace derivean::render::simulation
