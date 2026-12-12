#include "SimulationTestSupport.hpp"
#include "chemistry/constant/StandardState.hpp"
#include "equilibrium/fn/Equilibrate.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::test {
namespace {

using namespace equilibrium;
using chemistry::gasConstantJoulesPerMoleKelvin;

// Closed-form ideal dissociation at the reference point. These analytic
// endmembers are mathematical fixtures, not material properties.
void dissociation(int& failures) {
    constexpr std::array species{Species{{1.}, 3}, Species{{2.}, 3}};
    const Model model{species, [](double pressure, double temperature, std::span<MolarState> states) {
                          const double thermal = gasConstantJoulesPerMoleKelvin * temperature;
                          for (std::size_t index = 0; index < states.size(); ++index) {
                              const double capacity = (2.5 + index) * gasConstantJoulesPerMoleKelvin;
                              const double enthalpy = capacity * (temperature - 2600.);
                              const double gibbs = enthalpy - temperature * capacity * std::log(temperature / 2600.) +
                                                   thermal * std::log(pressure / 1.e5);
                              states[index] = {gibbs, thermal / pressure, enthalpy - thermal};
                          }
                          return true;
                      }};
    // At 1 bar the atom balance and x(A)^2 / x(A2) = 1 give n(A) = 1/sqrt(5).
    const auto fixed = solveAtPressureTemperature(model, {1.}, 1.e5, 2600.);
    requireSimulationCondition(failures, fixed.has_value(), "One atom mole in a dissociating ideal gas");
    if (fixed) {
        requireSimulationNear(failures, "A2 = 2A", fixed->speciesMoles[0], 1. / std::sqrt(5.), 1.e-11, "mol");
    }
    const double energy = -(1. + 1. / std::sqrt(5.)) * .5 * gasConstantJoulesPerMoleKelvin * 2600.;
    const auto inverse = solveAtVolumeEnergy(model, {1.}, -energy / 1.e5, energy, 2.e5, 3000.);
    requireSimulationCondition(failures, inverse.has_value(), "Recover pressure and temperature from energy");
    if (inverse) {
        requireSimulationNear(failures, "Gas recovered pressure", inverse->pressurePascals, 1.e5, 1.e-5, "Pa");
        requireSimulationNear(failures, "Gas recovered temperature", inverse->temperatureKelvin, 2600., 1.e-7, "K");
    }
    requireSimulationCondition(failures, !solveAtPressureTemperature(model, {1., 1.}, 1.e5, 2600.),
                               "No species carries second input element");
    requireSimulationCondition(failures, !solveAtVolumeEnergy(model, {1.}, 0., energy, 1.e5, 2600.),
                               "Reject zero volume");
}

void coexistence(int& failures) {
    constexpr std::array species{Species{{1.}, 7}, Species{{1.}, 2}, Species{{1.}, 4}};
    const Model model{species, [](double pressure, double temperature, std::span<MolarState> states) {
                          if (temperature < 1000. || temperature > 4000.) {
                              return false;
                          }
                          for (std::size_t index = 0; index < states.size(); ++index) {
                              const double volume = 1.e-5 + 2.e-6 * index;
                              const double enthalpy =
                                  50. * (temperature - 2000.) + 30000. * index + (index == 2 ? 60000. : 0.);
                              const double entropy = 50. * std::log(temperature / 2000.) + 15. * index;
                              states[index] = {enthalpy + (pressure - 1.e5) * volume - temperature * entropy, volume,
                                               enthalpy - 1.e5 * volume};
                          }
                          return true;
                      }};
    // dP/dT = 15 J/(K mol) / (2 cm³/mol). At 2400 K the tie pressure
    // is 3 GPa above the reference. The volume fixes 25% of phase two.
    constexpr double volume = 1.05e-5;
    constexpr double energy = 20000. + 7500. - 1.e5 * volume;
    const auto recovered = solveAtVolumeEnergy(model, {1.}, volume, energy, 2.e9, 2200.);
    requireSimulationCondition(failures, recovered.has_value(), "Solve within latent heat interval");
    if (recovered) {
        requireSimulationNear(failures, "Coexistence pressure", recovered->pressurePascals, 3.0001e9, 1., "Pa");
        requireSimulationNear(failures, "Coexistence temperature", recovered->temperatureKelvin, 2400., 1.e-6, "K");
        requireSimulationNear(failures, "Coexisting phase amount", recovered->speciesMoles[1], .25, 1.e-10, "mol");
        requireSimulationNear(failures, "Higher potential phase", recovered->speciesMoles[2], 0., 1.e-11, "mol");
    }
    for (double offset : {-100., 100.}) {
        const auto stable = solveAtPressureTemperature(model, {1.}, 3.0001e9, 2400. + offset);
        requireSimulationCondition(failures, stable.has_value(), "Select stable pure phase");
        if (stable) {
            requireSimulationNear(failures, "Single stable phase", stable->speciesMoles[offset > 0. ? 1 : 0], 1.,
                                  1.e-10, "mol");
        }
    }
    requireSimulationCondition(failures, !solveAtPressureTemperature(model, {1.}, 3.0001e9, 2400.),
                               "A pure tie without volume or energy does not fix a fraction");
    requireSimulationCondition(failures, !solveAtPressureTemperature(model, {1.}, 1.e5, 500.),
                               "Respect the thermodynamic model domain");
    requireSimulationCondition(failures, !solveAtVolumeEnergy(model, {1.}, 1.e-5, -1., 2.e5, 2000.),
                               "A single incompressible phase leaves pressure undetermined");
}

void triplePoint(int& failures) {
    // At 2600 K and one bar all three pure Gibbs energies vanish. The
    // volume / energy columns of this tie form an invertible linear
    // system with the atom balance. Construct a known interior solution.
    constexpr std::array species{Species{{1.}, 0}, Species{{1.}, 1}, Species{{1.}, 2}};
    const Model model{
        species, [](double pressure, double temperature, std::span<MolarState> states) {
            const double enthalpy = 50. * (temperature - 2600.);
            const double common = enthalpy - temperature * 50. * std::log(temperature / 2600.);
            for (std::size_t index = 0; index < 2; ++index) {
                const double latent = 36000. * index;
                const double volume = 1.e-5 + 2.e-6 * index;
                states[index] = {common + latent * (1. - temperature / 2600.) + (pressure - 1.e5) * volume, volume,
                                 enthalpy + latent - 1.e5 * volume};
            }
            const double thermal = gasConstantJoulesPerMoleKelvin * temperature;
            states[2] = {common + 280000. * (1. - temperature / 2600.) + thermal * std::log(pressure / 1.e5),
                         thermal / pressure, enthalpy + 280000. - thermal};
            return true;
        }};
    constexpr double volume = .3e-5 + .6 * 1.2e-5 + .1 * gasConstantJoulesPerMoleKelvin * 2600. / 1.e5;
    constexpr double energy = .6 * 36000. + .1 * 280000. - volume * 1.e5;
    const auto recovered = solveAtVolumeEnergy(model, {1.}, volume, energy, 2.e6, 3100.);
    requireSimulationCondition(failures, recovered.has_value(), "Recover three-phase split from volume and energy");
    if (recovered) {
        requireSimulationCondition(failures, recovered->phases.size() == 3, "Only occupied phases are returned");
        const auto& gas = recovered->phases.at(2);
        requireSimulationNear(failures, "Gas mass fraction", gas.massFraction, .1, 1.e-10, "kg/kg");
        requireSimulationNear(failures, "Gas volume fraction", gas.volumeFraction,
                              .1 * gasConstantJoulesPerMoleKelvin * 2600. / (1.e5 * volume), 1.e-10, "m³/m³");
        requireSimulationNear(failures, "Atom mass in gas", gas.elementMassesKilograms[chemistry::hydrogen],
                              .1 * .001008, 1.e-12, "kg");
        requireSimulationNear(failures, "Gas enthalpy", gas.enthalpyJoules, 28000., 1.e-5, "J");
        requireSimulationNear(failures, "Total enthalpy", recovered->enthalpyJoules, 49600., 1.e-5, "J");
        requireSimulationNear(failures, "Three-phase pressure", recovered->pressurePascals, 1.e5, 1.e-4, "Pa");
        requireSimulationNear(failures, "Three-phase temperature", recovered->temperatureKelvin, 2600., 1.e-6, "K");
        requireSimulationNear(failures, "Solid amount", recovered->speciesMoles[0], .3, 1.e-10, "mol");
        requireSimulationNear(failures, "Liquid amount", recovered->speciesMoles[1], .6, 1.e-10, "mol");
        requireSimulationNear(failures, "Gas amount", recovered->speciesMoles[2], .1, 1.e-10, "mol");
    }
}

void calibratedBoundary(int& failures) {
    // Integrate V = V0 / (1 + P/K) in pressure to obtain the Gibbs
    // increment. At the lower temperature limit only one-sided thermal
    // derivatives are available. Pressure must still be free to adjust.
    constexpr std::array species{Species{{1.}, 0}};
    const Model model{species, [](double pressure, double temperature, std::span<MolarState> states) {
                          if (temperature < 300. || temperature > 6000. || pressure < 1.e5 || pressure > 1.5e11) {
                              return false;
                          }
                          const double volume = 1.e-5 / (1. + pressure / 1.e11);
                          const double enthalpy = 60. * (temperature - 300.) + 1.e6 * std::log1p(pressure / 1.e11);
                          states[0] = {enthalpy - temperature * 60. * std::log(temperature / 300.), volume,
                                       enthalpy - pressure * volume};
                          return true;
                      }};
    constexpr double volume = 1.e-5 / 2.4;
    const double energy = 1.e6 * std::log(2.4) - 1.4e11 * volume;
    const auto recovered = solveAtVolumeEnergy(model, {1.}, volume, energy, 1.26e11, 330.);
    requireSimulationCondition(failures, recovered.has_value(), "Recover a state on the calibration boundary");
    if (recovered) {
        requireSimulationNear(failures, "Endpoint pressure", recovered->pressurePascals, 1.4e11, 2., "Pa");
        requireSimulationNear(failures, "Endpoint temperature", recovered->temperatureKelvin, 300., 1.e-7, "K");
    }
}

void traceStocks(int& failures) {
    // At pressure p the less stable solution costs another R T ln(2)
    // for every component. Its ideal mixing entropy is identical.
    std::array<Species, 2 * chemistry::elementCount> species{};
    Amounts atoms{};
    for (std::size_t element = 0; element < atoms.size(); ++element) {
        atoms[element] = std::ldexp(1.e20, -static_cast<int>(2 * element));
        for (std::size_t phase = 0; phase < 2; ++phase) {
            auto& member = species[2 * element + phase];
            member.atomsPerMolecule[element] = 1.;
            member.phase = phase;
        }
    }
    const Model model{species, [](double pressure, double temperature, std::span<MolarState> states) {
                          const double thermal = gasConstantJoulesPerMoleKelvin * temperature;
                          for (std::size_t index = 0; index < states.size(); ++index) {
                              const auto element = index / 2;
                              const double formation = -10000. * element;
                              states[index] = {formation + 1.e-5 * pressure + (index % 2) * thermal * std::log(2.),
                                               1.e-5, formation};
                          }
                          return true;
                      }};
    const auto solution = solveAtPressureTemperature(model, atoms, 120.e9, 3700.);
    requireSimulationCondition(failures, solution.has_value(), "All 25 elements including trace species");
    if (solution) {
        for (std::size_t element = 0; element < atoms.size(); ++element) {
            requireSimulationNear(failures, chemistry::elementNames[element], solution->speciesMoles[2 * element],
                                  atoms[element], atoms[element] * 1.e-11, "mol");
            requireSimulationCondition(failures, solution->speciesMoles[2 * element + 1] == 0.,
                                       "No remnants of the unstable solution");
        }
    }
}

void incompressibleMixture(int& failures) {
    constexpr std::array species{Species{{1., 0.}, 0}, Species{{0., 1.}, 0}};
    const Model model{species, [](double pressure, double temperature, std::span<MolarState> states) {
                          for (std::size_t index = 0; index < states.size(); ++index) {
                              const double volume = 1.e-5 * (index + 1);
                              const double entropy = 50. * std::log(temperature / 2500.);
                              const double energy = 50. * (temperature - 2500.) - (index + 1) * 500000.;
                              states[index] = {energy + pressure * volume - temperature * entropy, volume, energy};
                          }
                          return true;
                      }};
    for (double guess : {13.e9, 15.e9, 135.e9}) {
        requireSimulationCondition(failures, !solveAtVolumeEnergy(model, {.1, .9}, 1.9e-5, -950000., guess, 2500.),
                                   "Atom stocks fix the mixture volume at every pressure");
    }
}

void stoichiometry(int& failures) {
    constexpr std::array species{Species{{1., 0., 1.}, 1}, Species{{0., 1., 2.}, 1}, Species{{1., 1., 3.}, 2}};
    const Model model{species, [](double, double temperature, std::span<MolarState> states) {
                          states[0] = states[1] = {0., 1.e-5, 0.};
                          states[2] = {gasConstantJoulesPerMoleKelvin * temperature * std::log(.16), 2.e-5, 0.};
                          return true;
                      }};
    // At coexistence x(AO) x(BO2) = 0.16. With two A and one B the
    // solution uses x(AO) = 0.8, n(ABO3) = 2/3.
    const auto solution = solveAtPressureTemperature(model, {2., 1., 4.}, 1.e5, 3000.);
    requireSimulationCondition(failures, solution.has_value(), "Dependent oxygen balance");
    if (solution) {
        requireSimulationNear(failures, "ABO3 crystal", solution->speciesMoles[2], 2. / 3., 1.e-10, "mol");
    }
    requireSimulationCondition(failures, !solveAtPressureTemperature(model, {2., 1., 4.1}, 1.e5, 3000.),
                               "Reject inconsistent dependent oxygen balance");
}

} // namespace

int runEquilibriumTests() {
    int failures = 0;
    dissociation(failures);
    coexistence(failures);
    triplePoint(failures);
    incompressibleMixture(failures);
    calibratedBoundary(failures);
    stoichiometry(failures);
    traceStocks(failures);
    return failures;
}

} // namespace derivean::simulation::test
