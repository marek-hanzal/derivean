#include "radiative-cooling/fn/EvaluateRadiativeCooling.hpp"

#include "material/constant/ThermodynamicConstants.hpp"
#include "material/fn/BlackbodyRadiation.hpp"

#include <cmath>

namespace derivean::simulation::radiativeCooling {

RadiativeCoolingState evaluateRadiativeCooling(
    const ThermalReservoir& reservoir,
    double elapsedSeconds
) noexcept {
    const double initialTemperatureKelvin =
        reservoir.initialEnergyJoulesPerSquareMeter / reservoir.heatCapacityJoulesPerSquareMeterKelvin;
    const double initialTemperatureCubed =
        initialTemperatureKelvin * initialTemperatureKelvin * initialTemperatureKelvin;
    const double coolingRatePerSecond = reservoir.emissivity *
        material::stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth *
        initialTemperatureCubed / reservoir.heatCapacityJoulesPerSquareMeterKelvin;
    // Integrate d(1/T^3)/dt = 3 epsilon sigma / C (Stefan and Boltzmann, docs/credits.md).
    // Evaluate the small loss directly so a short interval cannot round it to zero.
    const double logarithmOfRetainedFraction = -std::log1p(3.0 * coolingRatePerSecond * elapsedSeconds) / 3.0;
    const double storedEnergy = reservoir.initialEnergyJoulesPerSquareMeter * std::exp(logarithmOfRetainedFraction);
    const double emittedEnergy = -reservoir.initialEnergyJoulesPerSquareMeter * std::expm1(logarithmOfRetainedFraction);
    const double temperatureKelvin = storedEnergy / reservoir.heatCapacityJoulesPerSquareMeterKelvin;
    return {
        .temperatureKelvin = temperatureKelvin,
        .storedEnergyJoulesPerSquareMeter = storedEnergy,
        .emittedEnergyJoulesPerSquareMeter = emittedEnergy,
        .radiativeFluxWattsPerSquareMeter =
            material::computeRadiativeHeatFluxWattsPerSquareMeter(reservoir.emissivity, temperatureKelvin, 0.0),
    };
}

} // namespace derivean::simulation::radiativeCooling
