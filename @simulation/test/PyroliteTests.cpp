#include "SimulationTestSupport.hpp"
#include "interior/fn/MantleThermodynamics.hpp"
#include "pyrolite/fn/LiquidState.hpp"

#include <cmath>

namespace derivean::simulation::test {
namespace {

void checkLiquidPotential(int& failures, double pressure, double temperature) {
    const auto state = pyrolite::liquidAtPressureTemperature(pressure, temperature);
    requireSimulationCondition(failures, state.has_value(), "Compressed liquid root converged");
    if (!state) {
        return;
    }
    const double density = state->densityKilogramsPerCubicMeter;
    const auto& properties = state->properties;
    requireSimulationNear(failures, "Liquid pressure", properties.pressurePascals, pressure, .005, "Pa");
    requireSimulationCondition(
        failures, properties.isothermalBulkModulusPascals > 0. && properties.thermalExpansionPerKelvin > 0.,
        "Stable branch");
    constexpr double mass = 2.5;
    const auto recovered =
        pyrolite::liquidAtVolumeEnergy(mass, mass / density, mass * state->relativeInternalEnergyJoulesPerKilogram);
    requireSimulationCondition(failures, recovered.has_value(), "Liquid volume-energy inverse");
    if (recovered) {
        requireSimulationNear(failures, "Inverse temperature", recovered->temperatureKelvin, temperature, 1.e-9, "K");
        requireSimulationNear(failures, "Inverse pressure", recovered->properties.pressurePascals, pressure, .01, "Pa");
    }
    constexpr double step = .1;
    const auto warmer = pyrolite::liquidAtPressureTemperature(pressure, temperature + step).value();
    const auto cooler = pyrolite::liquidAtPressureTemperature(pressure, temperature - step).value();
    const double enthalpySlope =
        (warmer.relativeEnthalpyJoulesPerKilogram - cooler.relativeEnthalpyJoulesPerKilogram) / (2. * step);
    const double entropySlope =
        (warmer.relativeEntropyJoulesPerKilogramKelvin - cooler.relativeEntropyJoulesPerKilogramKelvin) / (2. * step);
    requireSimulationNear(failures, "Enthalpy slope at fixed pressure", enthalpySlope,
                          properties.heatCapacityJoulesPerKilogramKelvin, 1.e-4, "J/(kg K)");
    requireSimulationNear(failures, "Entropy slope at fixed pressure", temperature * entropySlope, enthalpySlope, 1.e-4,
                          "J/(kg K)");
    requireSimulationNear(failures, "Dilatation",
                          (cooler.densityKilogramsPerCubicMeter - warmer.densityKilogramsPerCubicMeter) /
                              (2. * step * density),
                          properties.thermalExpansionPerKelvin, 1.e-11, "1/K");
}

} // namespace

int runPyroliteTests() {
    int failures = 0;
    using pyrolite::liquidAtPressureTemperature;
    for (double pressure : {1.e5, 47.e9, 135.e9}) {
        for (double temperature : {2100., 3500., 4000., 5000., 5400.}) {
            checkLiquidPotential(failures, pressure, temperature);
        }
    }
    for (double temperature : {2000., 3500., 3853., 5000., 5500.}) {
        for (double pressure : {0., 140.e9}) {
            const auto liquid = liquidAtPressureTemperature(pressure, temperature).value();
            const auto inverse = pyrolite::liquidAtVolumeEnergy(1., 1. / liquid.densityKilogramsPerCubicMeter,
                                                                liquid.relativeInternalEnergyJoulesPerKilogram);
            requireSimulationCondition(failures,
                                       inverse.has_value() && inverse->properties.pressurePascals >= 0. &&
                                           inverse->properties.pressurePascals <= 140.e9,
                                       "Inverse at liquid endpoints");
        }
    }
    const auto reference = liquidAtPressureTemperature(0., 3500.).value();
    requireSimulationNear(failures, "Liquid energy origin", reference.relativeInternalEnergyJoulesPerKilogram, 0.,
                          1.e-7, "J/kg");
    requireSimulationNear(failures, "Liquid entropy origin", reference.relativeEntropyJoulesPerKilogramKelvin, 0.,
                          1.e-10, "J/(kg K)");
    // Caracas Table 2, unused intermediate isotherm. Check against its fitted uncertainty.
    requireSimulationNear(failures, "Pyrolite at 4000 K",
                          liquidAtPressureTemperature(0., 4000.)->densityKilogramsPerCubicMeter, 2030., 70., "kg/m³");
    requireSimulationCondition(
        failures,
        !liquidAtPressureTemperature(-1., 4000.) && !liquidAtPressureTemperature(140.e9 + 1., 4000.) &&
            !liquidAtPressureTemperature(1.e5, 6000.) && !pyrolite::liquidAtVolumeEnergy(0., 1., 0.) &&
            !pyrolite::liquidAtVolumeEnergy(2150., 1., 1.e14),
        "Reject unsupported states without clamping");
    return failures;
}

} // namespace derivean::simulation::test
