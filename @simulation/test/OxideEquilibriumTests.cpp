#include "SimulationTestSupport.hpp"
#include "chemistry/constant/MolarMass.hpp"
#include "chemistry/constant/StandardState.hpp"
#include "equilibrium/fn/Equilibrate.hpp"
#include "equilibrium/fn/RegularSolution.hpp"
#include "silicate-equilibrium/fn/OxideBalance.hpp"
#include "silicate-equilibrium/fn/ThermalProperties.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace derivean::simulation::test {
namespace {

equilibrium::Amounts atoms(double iron) {
    equilibrium::Amounts result{};
    result[chemistry::magnesium] = 1.;
    result[chemistry::iron] = iron;
    result[chemistry::silicon] = .84;
    result[chemistry::oxygen] = 1. + iron + 2. * .84;
    return result;
}

void roundTrip(int& failures, double pressure, double temperature, double expectedGibbs, double liquidFraction) {
    const auto& model = silicate::oxideModel();
    const auto composition = atoms(.12);
    const auto fixed = equilibrium::solveAtPressureTemperature(model, composition, pressure, temperature);
    requireSimulationCondition(failures, fixed.has_value(), "Condensed equilibrium at fixed pressure and temperature");
    if (!fixed) {
        return;
    }
    // Independent constrained minimization in nine species amounts against
    // uncompressed BurnMan potentials with the same stoichiometric constraints.
    requireSimulationNear(failures, "Minimum Gibbs energy", fixed->gibbsJoules, expectedGibbs, .02, "J");
    double liquid = 0.;
    for (const auto& phase : fixed->phases) {
        if (silicate::phaseNames[phase.phase] == "liquid") {
            liquid = phase.massFraction;
        }
    }
    requireSimulationNear(failures, "Condensed liquid fraction", liquid, liquidFraction, .00002, "1");
    const auto recovered = equilibrium::solveAtVolumeEnergy(
        model, composition, fixed->volumeCubicMeters, fixed->internalEnergyJoules, pressure * .99, temperature * 1.01);
    requireSimulationCondition(failures, recovered.has_value(), "Recover equilibrium from volume and internal energy");
    if (recovered) {
        requireSimulationNear(failures, "Pressure", recovered->pressurePascals, pressure, 20., "Pa");
        requireSimulationNear(failures, "Temperature", recovered->temperatureKelvin, temperature, 1.e-6, "K");
        for (std::size_t member = 0; member < fixed->speciesMoles.size(); ++member) {
            requireSimulationNear(failures, "Recovered species", recovered->speciesMoles[member],
                                  fixed->speciesMoles[member], 1.e-8, "mol");
        }
    }
}

void derivativeChecks(int& failures) {
    const auto solve = [](double pressure, double temperature) {
        return equilibrium::solveAtPressureTemperature(silicate::oxideModel(), atoms(.12), pressure, temperature);
    };
    constexpr double pressure = 50.e9, temperature = 3450.;
    const auto center = solve(pressure, temperature);
    const auto compressed = solve(pressure + 1.e6, temperature);
    const auto expanded = solve(pressure - 1.e6, temperature);
    const auto hotter = solve(pressure, temperature + .1);
    const auto colder = solve(pressure, temperature - .1);
    if (!(center && compressed && expanded && hotter && colder)) {
        return requireSimulationCondition(failures, false, "Equilibrium derivative stencil");
    }
    const auto response = silicate::thermalProperties(*center);
    requireSimulationCondition(failures, response.has_value(), "Stable thermal response including partitioning");
    if (response) {
        const double capacity = (hotter->enthalpyJoules - colder->enthalpyJoules) / (.2 * center->massKilograms);
        requireSimulationNear(failures, "Heat capacity at smaller step",
                              response->isobaricHeatCapacityJoulesPerKilogramKelvin, capacity, .02, "J/kg/K");
        const double expansion =
            (center->volumeCubicMeters - (compressed->enthalpyJoules - expanded->enthalpyJoules) / 2.e6) /
            (temperature * center->volumeCubicMeters);
        requireSimulationNear(failures, "Thermal expansion from pressure derivative of enthalpy",
                              response->expansionPerKelvin, expansion, 1.e-9, "1/K");
    }
    const double entropy = (colder->gibbsJoules - hotter->gibbsJoules) / .2;
    const double volume = (compressed->gibbsJoules - expanded->gibbsJoules) / 2.e6;
    requireSimulationNear(failures, "Pressure derivative of total Gibbs energy", volume, center->volumeCubicMeters,
                          2.e-12, "m³");
    requireSimulationNear(failures, "Formation energy including excess terms", center->internalEnergyJoules,
                          center->gibbsJoules + temperature * entropy - pressure * volume, .1, "J");
}

void silicaTransition(int& failures) {
    auto composition = atoms(.12);
    composition[chemistry::silicon] = 2.;
    composition[chemistry::oxygen] = 5.12;
    // At 87 GPa the SLB_2011 stishovite order parameter vanishes at 3000 K.
    for (const double temperature : {2990., 3000., 3010.}) {
        const auto state =
            equilibrium::solveAtPressureTemperature(silicate::oxideModel(), composition, 87.e9, temperature);
        requireSimulationCondition(failures, state && state->speciesMoles[4] > 0.,
                                   "Stishovite is present near its transition");
        if (state) {
            requireSimulationCondition(failures,
                                       silicate::thermalProperties(*state).has_value() == (temperature != 3000.),
                                       "Never differentiate across the Landau singularity");
        }
    }
}

void stability(int& failures) {
    // At W = 3 RT a symmetric regular solution has two distinct minima.
    // The central stationary point is unstable. Refuse an unsupported split.
    std::array<equilibrium::Species, 3> species{};
    for (std::size_t member = 0; member < species.size(); ++member) {
        species[member].atomsPerMolecule[member] = 1.;
    }
    constexpr double temperature = 3000.;
    constexpr double interaction = 3. * chemistry::gasConstantJoulesPerMoleKelvin * temperature;
    const auto constant = [](double, double, std::span<equilibrium::MolarState> states) {
        std::ranges::fill(states, equilibrium::MolarState{0., 1.e-5, -1.});
        return true;
    };
    equilibrium::Model model{species, constant, equilibrium::TernaryInteraction{0, {interaction, interaction}}};
    requireSimulationCondition(failures,
                               !equilibrium::solveAtPressureTemperature(model, {.25, .25, .5}, 1.e5, temperature),
                               "Refuse an unstable homogeneous phase");
    for (const double third : {.01, .99}) {
        const double half = .5 * (1. - third);
        const auto stable = equilibrium::solveAtPressureTemperature(model, {half, half, third}, 1.e5, temperature);
        requireSimulationCondition(failures, stable.has_value(), "Select the global minimum on either side of the gap");
        if (stable) {
            requireSimulationNear(failures, "Excess energy at stable composition", stable->internalEnergyJoules,
                                  -1. + third * (1. - third) * interaction, 1.e-6, "J");
        }
    }
    // With negligible second member the two maxima solve
    // log(s/(1-s)) + 3(1-2s) = bias. An intervening minimum cannot win.
    const auto optimum = [&](double bias) {
        equilibrium::detail::Evaluation point;
        point.temperatureKelvin = temperature;
        point.pressurePascals = 1.e5;
        point.partial.assign(3, {0., 1.e-5, -1.});
        point.fractions = {0., -1000., bias};
        return equilibrium::detail::regularSolution(*model.interaction, point, {0, 1, 2});
    };
    const auto symmetric = optimum(0.);
    requireSimulationCondition(failures, symmetric.ambiguous && std::isfinite(symmetric.score),
                               "Detect two tied optima independently of Newton convergence");
    requireSimulationNear(failures, "Left minimum of Gibbs energy", optimum(-.025).fractions[2], .0680844553875, 1.e-12,
                          "1");
    requireSimulationNear(failures, "Right minimum of Gibbs energy", optimum(.025).fractions[2], .9319155446125, 1.e-12,
                          "1");
    // A species-dependent shift of elemental reference moves the initial
    // search near the unstable stationary point but cannot change the split.
    model.evaluate = [&](double pressure, double thermal, std::span<equilibrium::MolarState> states) {
        constant(pressure, thermal, states);
        states[2].gibbsJoulesPerMole = -(std::log(2.) + .414) * chemistry::gasConstantJoulesPerMoleKelvin * thermal;
        return true;
    };
    const auto shifted = equilibrium::solveAtPressureTemperature(model, {.495, .495, .01}, 1.e5, temperature);
    requireSimulationCondition(failures, shifted.has_value(), "Unstable stationary point cannot hide the minimum");
    if (shifted) {
        requireSimulationNear(failures, "Unchanged stock after reference shift", shifted->speciesMoles[2], .01, 1.e-12,
                              "mol");
    }
    model.interaction->entropyJoulesPerMoleKelvin[1] = std::numeric_limits<double>::quiet_NaN();
    requireSimulationCondition(failures,
                               !equilibrium::solveAtPressureTemperature(model, {.495, .495, .01}, 1.e5, temperature),
                               "Invalid interaction cannot be mistaken for an absent phase");
    model.interaction->entropyJoulesPerMoleKelvin[1] = 0.;
    model.interaction->phase = 7;
    requireSimulationCondition(failures,
                               !equilibrium::solveAtPressureTemperature(model, {.25, .25, .5}, 1.e5, temperature),
                               "Missing interaction phase cannot silently become ideal");
}

void partition(int& failures) {
    auto elements = atoms(.12);
    for (std::size_t index = 0; index < elements.size(); ++index) {
        elements[index] *= chemistry::kilogramsPerMole[index];
    }
    elements[chemistry::oxygen] += .003;
    elements[chemistry::aluminium] = .002;
    const auto balance = silicate::oxideBalance(elements, 50.e9, 3450.);
    elements[chemistry::iron] *= .5;
    const auto lean = silicate::oxideBalance(elements, 50.e9, 3450.);
    requireSimulationCondition(failures, balance && lean && balance->liquidMassFraction > lean->liquidMassFraction,
                               "Iron changes the liquid fraction at the same pressure and temperature");
    if (balance) {
        requireSimulationNear(failures, "Unassigned oxygen", balance->unassignedKilograms[chemistry::oxygen], .003,
                              1.e-14, "kg");
        requireSimulationNear(failures, "Unassigned aluminium", balance->unassignedKilograms[chemistry::aluminium],
                              .002, 1.e-14, "kg");
        requireSimulationNear(failures, "FeO in melt", balance->condensed.speciesMoles[7], .07695, 1.e-5, "mol");
    }
    requireSimulationCondition(
        failures, !silicate::oxideBalance(elements, 24.e9, 3450.) && !silicate::oxideBalance(elements, 50.e9, 5501.),
        "Unresolved conditions stay unknown");
    elements[chemistry::oxygen] = 0.;
    requireSimulationCondition(failures, !silicate::oxideBalance(elements, 50.e9, 3450.), "No borrowed oxygen");
}

} // namespace

int runOxideEquilibriumTests() {
    int failures = 0;
    roundTrip(failures, 50.e9, 3450., -968151.56236, .09929);
    roundTrip(failures, 130.e9, 5000., 126195.97851, .23347);
    derivativeChecks(failures);
    partition(failures);
    stability(failures);
    silicaTransition(failures);
    return failures;
}

} // namespace derivean::simulation::test
