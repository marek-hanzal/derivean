#include "planet/fn/BuildPlanetAtmosphereUniforms.hpp"

#include "planet/atmosphere/fn/AtmosphereThermodynamics.hpp"

#include <algorithm>

namespace derivean::render::simulation {

PlanetAtmosphereUniforms buildPlanetAtmosphereUniforms(
    const derivean::simulation::planet::PlanetConfiguration& planetConfiguration,
    const derivean::simulation::pipeline::SimulationPlanToggleState& activeProcessToggles
) noexcept {
    const auto& atmosphereConfiguration = planetConfiguration.atmosphereConfiguration;
    const double surfaceGravity = std::max(planetConfiguration.surfaceGravityMetersPerSecondSquared, 0.0);
    const double specificGasConstant =
        derivean::simulation::planet::computeAtmosphereSpecificGasConstantJoulesPerKilogramKelvin(
            atmosphereConfiguration
        );
    const double poissonExponent =
        derivean::simulation::planet::computeAtmospherePoissonExponent(atmosphereConfiguration);
    const double longwaveMassAbsorptionCoefficient =
        derivean::simulation::planet::computeAtmosphereLongwaveMassAbsorptionCoefficient(
            atmosphereConfiguration, surfaceGravity
        );
    const double shortwaveMassAbsorptionCoefficient =
        derivean::simulation::planet::computeAtmosphereShortwaveMassAbsorptionCoefficient(
            atmosphereConfiguration, surfaceGravity
        );
    const double minimumTemperature = std::max(atmosphereConfiguration.minimumAtmosphereTemperatureKelvin, 0.0);
    const double maximumTemperature =
        std::max(atmosphereConfiguration.maximumAtmosphereTemperatureKelvin, minimumTemperature);

    PlanetAtmosphereUniforms uniforms{};
    uniforms.atmosphereFlagsAndThermodynamics = glm::vec4{
        activeProcessToggles.enablePlanetaryAtmosphere ? 1.0f : 0.0f,
        static_cast<float>(std::max(atmosphereConfiguration.specificHeatCapacityJoulesPerKilogramKelvin, 0.0)),
        static_cast<float>(std::max(specificGasConstant, 0.0)),
        static_cast<float>(std::max(poissonExponent, 0.0)),
    };
    uniforms.atmosphereOpticalParameters = glm::vec4{
        static_cast<float>(std::max(longwaveMassAbsorptionCoefficient, 0.0)),
        static_cast<float>(std::max(shortwaveMassAbsorptionCoefficient, 0.0)),
        static_cast<float>(std::max(atmosphereConfiguration.sensibleHeatTransferCoefficient, 0.0)),
        static_cast<float>(std::max(atmosphereConfiguration.minimumSurfaceWindSpeedMetersPerSecond, 0.0)),
    };
    uniforms.atmosphereConvectionAndBounds = glm::vec4{
        atmosphereConfiguration.enableDryConvectiveAdjustment ? 1.0f : 0.0f,
        static_cast<float>(atmosphereConfiguration.convectiveAdjustmentTimescaleSeconds),
        static_cast<float>(minimumTemperature),
        static_cast<float>(maximumTemperature),
    };
    uniforms.atmosphereGravityAndReserved = glm::vec4{
        static_cast<float>(surfaceGravity),
        0.0f,
        0.0f,
        0.0f,
    };
    return uniforms;
}

} // namespace derivean::render::simulation
