#include "SimulationTestSupport.hpp"
#include "atmosphere/fn/GasColumnMoles.hpp"
#include "atmosphere/fn/GasElements.hpp"
#include "surface-contact/fn/EquilibrateVolatiles.hpp"
#include "surface-contact/fn/SurfaceContact.hpp"
#include "surface-contact/fn/SurfaceEnthalpy.hpp"
#include <limits>

namespace derivean::simulation::test {
namespace {
using namespace atmosphere;

void checkThermodynamics(int& failures) {
    // Chase (1998) independent Shomate increments on the same formation datum.
    // Tolerances cover the measured differences of the two polynomial fits.
    const auto properties = gasProperties(4000.).value();
    requireSimulationNear(failures, "CO enthalpy", properties.enthalpyJoulesPerMole[carbonMonoxide], 20458.074, 25.,
                          "J/mol");
    requireSimulationNear(failures, "OH enthalpy", properties.enthalpyJoulesPerMole[hydroxyl], 164219.517, 750.,
                          "J/mol");
    requireSimulationNear(failures, "CO chemical potential", properties.gibbsOverGasConstantTemperature[carbonMonoxide],
                          -33.588625, .001, "G/RT");
    requireSimulationNear(failures, "OH chemical potential", properties.gibbsOverGasConstantTemperature[hydroxyl],
                          -27.242593, .008, "G/RT");
    requireSimulationCondition(
        failures, !gasProperties(1999.) && !gasProperties(5501.) && gasProperties(2000.) && gasProperties(5500.),
        "Gas interval");
    requireSimulationNear(failures, "Saturation at the fit boundary", saturationBars(4000.), 14.38387410994146, 1.e-11,
                          "bar");
    for (double temperature : {3500., 4000., 4500.}) {
        const double derivative =
            (std::log(saturationBars(temperature + .001)) - std::log(saturationBars(temperature - .001))) / .002;
        requireSimulationNear(failures, "Clausius-Clapeyron heat from centered difference",
                              derivative * temperature * temperature * 8.31446261815324 / .030,
                              vaporizationJoulesPerKilogram(temperature), 2., "J/kg");
    }
}

// Closed dry solution at 3500 K. For pure vapor P = g m / A. Prepare three
// different initial partitions with identical total heat, including latent heat.
void checkDryPair(int& failures) {
    constexpr double mass = 3.e6, saturated = 18781.760777552807, latent = 14831602.054775674;
    constexpr double specific = 1020686. + 2070. * (3500. - 2014.497);
    for (double vapor : {0., saturated, 2. * saturated}) {
        SurfacePair pair;
        pair.rockElements[chemistry::silicon] = .46 * (mass - vapor);
        pair.rockElements[chemistry::oxygen] = .54 * (mass - vapor);
        pair.column.vaporElements[chemistry::silicon] = .46 * vapor;
        pair.column.vaporElements[chemistry::oxygen] = .54 * vapor;
        pair.column.contactTemperatureKelvin = 3500.;
        pair.rockEnthalpyJoules = (mass - vapor) * specific + (saturated - vapor) * latent;
        const auto after = surfaceContact(pair, 10., 0.).value();
        requireSimulationNear(failures, "Dry contact", after.column.contactTemperatureKelvin, 3500., 1.e-8, "K");
        requireSimulationNear(failures, "Dry net exchange", after.column.massFromRockKilograms, saturated - vapor,
                              1.e-6, "kg");
        requireSimulationNear(failures, "Vapor weight", after.column.surfacePressurePascals, saturated * 10., 1.e-5,
                              "Pa");
        requireSimulationNear(failures, "Closed enthalpy",
                              (after.rockEnthalpyJoules + after.column.gasEnthalpyJoules) /
                                  (mass * specific + saturated * latent),
                              1., 1.e-12, "ratio");
    }
    const auto depleted =
        equilibrateVolatiles({}, 1., 10., 3500., gasProperties(3500.)->gibbsOverGasConstantTemperature);
    requireSimulationCondition(failures, depleted && depleted->vaporKilograms == 1. && depleted->pressurePascals == 10.,
                               "Vapor cannot exceed the dry inventory");
}

// Carbon dioxide formation enthalpy exactly offsets the dry vapor heat.
// The two equivalent operations scale and sum in different orders.
void checkColumnCancellation(int& failures) {
    InitialAtmosphere gas;
    auto& column = gas.columns.emplace_back();
    column.contactTemperatureKelvin = 3500.;
    column.vaporElements[chemistry::silicon] = 1.;
    const auto properties = gasProperties(3500.).value();
    const double heat = columnEnthalpy({}, 1., 3500., properties);
    const double moles = -heat / properties.enthalpyJoulesPerMole[carbonDioxide];
    column.gasMoles[carbonDioxide] = moles;
    column.surfacePressurePascals =
        saturationBars(3500.) * chemistry::referencePressurePascals * (1. + moles * vaporKilogramsPerMole);
    const std::array areas{10. * (1. + moles * carbonDioxideMass) / column.surfacePressurePascals};
    column.gasEnthalpyJoules = heat * std::numeric_limits<double>::epsilon();
    requireSimulationCondition(failures, summarizeColumns(gas, areas, 10.) && gasColumnMoles(gas, areas, 10.),
                               "Near-zero signed enthalpy remains valid within component roundoff");
    gas.columns.front().gasEnthalpyJoules = heat * 1.e-10;
    requireSimulationCondition(failures, !gasColumnMoles(gas, areas, 10.),
                               "A real imbalance still fails when signed enthalpy cancels");
}

void checkWetPair(int& failures) {
    SurfacePair pair;
    for (std::size_t index = chemistry::fluorine; index < chemistry::elementCount; ++index) {
        pair.rockElements[index] = 100. * (index + 1);
    }
    pair.rockElements[chemistry::oxygen] = 1.3e6;
    pair.rockElements[chemistry::silicon] = 1.6e6;
    pair.rockElements[chemistry::hydrogen] = 300.;
    pair.rockElements[chemistry::nitrogen] = 2.;
    pair.rockElements[chemistry::carbon] = 5.;
    pair.rockEnthalpyJoules = totalKilograms(pair.rockElements) * magma::referenceEnthalpyJoulesPerKilogram(4700.);
    pair.column.gasMoles = {1.e6, 1.e6, 5.e7, 5.e6, 4.e5, 1000.};
    pair.column.contactTemperatureKelvin = 2700.;
    const auto result = surfaceContact(pair, 9., 0.).value();
    // Independent 13-variable solution using the stoichiometric null space,
    // with absolute tolerances covering both root solves. See architecture.md.
    requireSimulationNear(failures, "Closed wet contact", result.column.contactTemperatureKelvin, 3888.603090917117,
                          1.e-8, "K");
    requireSimulationNear(failures, "Wet vapor", totalKilograms(result.column.vaporElements), 109576.928120766, 1.e-5,
                          "kg");
    requireSimulationNear(failures, "Wet hydroxyl", result.column.gasMoles[hydroxyl], 359377.39638986, 1.e-5, "mol");
    const auto repeated = surfaceContact(result, 9., 0.).value();
    requireSimulationNear(failures, "Another solve cannot spend the same heat twice",
                          repeated.column.energyFromRockJoules / pair.rockEnthalpyJoules, 0., 1.e-12, "ratio");
    const auto incoming = gasElements(pair.column.gasMoles, 1.);
    const auto outgoing = gasElements(result.column.gasMoles, 1.);
    for (std::size_t index = 0; index < chemistry::elementCount; ++index) {
        const double before = incoming[index] + pair.rockElements[index];
        const double after = outgoing[index] + result.column.vaporElements[index] + result.rockElements[index];
        requireSimulationNear(failures, chemistry::elementNames[index], after, before, 1.e-12 * before, "kg");
    }
    auto alternate = pair;
    alternate.column.gasMoles[carbonMonoxide] += 1.e6;
    alternate.column.gasMoles[carbonDioxide] -= 1.e6;
    alternate.column.gasMoles[molecularOxygen] += 5.e5;
    const auto shifted = surfaceContact(alternate, 9., 0.).value();
    requireSimulationCondition(failures,
                               shifted.column.contactTemperatureKelvin > result.column.contactTemperatureKelvin,
                               "Endothermic CO2 dissociation carries energy even for identical atom counts");
    pair.rockElements[chemistry::oxygen] = 0.;
    requireSimulationCondition(failures, !surfaceContact(pair, 9., 0.),
                               "No oxygen to supply the dissolved equivalents");
}
} // namespace

int runSurfaceContactTests() {
    int failures = 0;
    checkThermodynamics(failures);
    checkDryPair(failures);
    checkWetPair(failures);
    checkColumnCancellation(failures);
    return failures;
}
} // namespace derivean::simulation::test
