#include "silicate-equilibrium/fn/OxideBalance.hpp"

#include "chemistry/constant/MolarMass.hpp"
#include "chemistry/constant/StandardState.hpp"
#include "equilibrium/fn/Equilibrate.hpp"
#include "silicate-equilibrium/fn/OxidePotentials.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <utility>

namespace derivean::simulation::silicate {
namespace {

constexpr equilibrium::Species oxide(std::size_t phase, double magnesium, double iron, double silicon) {
    equilibrium::Amounts formula{};
    formula[chemistry::magnesium] = magnesium;
    formula[chemistry::iron] = iron;
    formula[chemistry::silicon] = silicon;
    formula[chemistry::oxygen] = magnesium + iron + 2. * silicon;
    return {formula, phase};
}

constexpr std::size_t liquid = 4;
constexpr std::array species{oxide(0, 1, 0, 0),      oxide(0, 0, 1, 0), // ferropericlase
                             oxide(1, 1, 0, 1),      oxide(1, 0, 1, 1), // bridgmanite
                             oxide(2, 0, 0, 1),      oxide(3, 0, 0, 1), // silica polymorphs
                             oxide(liquid, 1, 0, 0), oxide(liquid, 0, 1, 0), oxide(liquid, 0, 0, 1)};

// Miyazaki & Korenaga (2019), eq. 11 and Table 2, n=1 excluding
// chondrite. Transform W at 1 bar and 1500 K to constant excess U.
constexpr equilibrium::TernaryInteraction liquidInteraction() {
    equilibrium::TernaryInteraction interaction{liquid, {-127000., -100000.}, {1.31e-6, .47e-6}, {3.4, 53.}};
    for (std::size_t index = 0; index < 2; ++index) {
        interaction.internalEnergyJoulesPerMole[index] +=
            1500. * interaction.entropyJoulesPerMoleKelvin[index] -
            chemistry::referencePressurePascals * interaction.volumeCubicMetersPerMole[index];
    }
    return interaction;
}

} // namespace

const equilibrium::Model& oxideModel() {
    static const equilibrium::Model model{species, oxidePotentials, liquidInteraction()};
    return model;
}

std::optional<OxideBalance> oxideBalance(const chemistry::ElementMasses& elementsKilograms, double pressurePascals,
                                         double temperatureKelvin) {
    const double total = std::accumulate(elementsKilograms.begin(), elementsKilograms.end(), 0.);
    if (!(total > 0.) || !std::isfinite(total) || !std::ranges::all_of(elementsKilograms, [](double mass) {
            return mass >= 0.;
        })) {
        return {};
    }
    equilibrium::Amounts amounts{};
    auto unassigned = elementsKilograms;
    for (const auto element : {chemistry::magnesium, chemistry::iron, chemistry::silicon}) {
        amounts[element] = elementsKilograms[element] / chemistry::kilogramsPerMole[element];
        unassigned[element] = 0.;
    }
    amounts[chemistry::oxygen] =
        amounts[chemistry::magnesium] + amounts[chemistry::iron] + 2. * amounts[chemistry::silicon];
    unassigned[chemistry::oxygen] -= amounts[chemistry::oxygen] * chemistry::kilogramsPerMole[chemistry::oxygen];
    if (unassigned[chemistry::oxygen] < 0.) {
        return {};
    }
    auto state = equilibrium::solveAtPressureTemperature(oxideModel(), amounts, pressurePascals, temperatureKelvin);
    if (!state) {
        return {};
    }
    double liquidFraction = 0.;
    for (const auto& phase : state->phases) {
        if (phase.phase == liquid) {
            liquidFraction = phase.massFraction;
        }
    }
    const double covered = (elementsKilograms[chemistry::magnesium] + elementsKilograms[chemistry::iron] +
                            elementsKilograms[chemistry::silicon] +
                            amounts[chemistry::oxygen] * chemistry::kilogramsPerMole[chemistry::oxygen]) /
                           total;
    // Kimura et al. (2017) measured MgO up to 45 GPa and Fu et al. (2024)
    // measured FeO from 29 GPa. Expose continuation of either Simon curve.
    return OxideBalance{std::move(*state),      unassigned, covered, liquidFraction, pressurePascals > 45.e9,
                        pressurePascals < 29.e9};
}

} // namespace derivean::simulation::silicate
