#include "SimulationTestSupport.hpp"
#include "atmosphere/fn/FormationEnthalpy.hpp"
#include "atmosphere/fn/GasElements.hpp"
#include "chemistry/fn/OxideAmounts.hpp"

#include <limits>

namespace derivean::simulation::test {
namespace {

void checkOxides(int& failures) {
    using namespace chemistry;
    // The five major oxides in 100 g of Sossi et al. (2020) experimental glass.
    // Expand the reported oxides independently. Oxygen here is a stoichiometric
    // check of the reporting convention, with no independent measurement of valence.
    ElementMasses glass{};
    glass[silicon] = .021749830234841802;
    glass[aluminium] = .0023128713920028246;
    glass[iron] = .00656048939368632;
    glass[magnesium] = .022945743598650258;
    glass[calcium] = .001472273481106336;
    glass[oxygen] = .04440879189971246;
    const auto equivalents = oxideAmounts(glass).value();
    const auto budget = oxygenBudget(equivalents).value();
    requireSimulationNear(failures, "Al2O3", equivalents.moles[aluminium] * 101.961, 4.37, 1.e-12, "g");
    requireSimulationNear(failures, "SiO2", equivalents.moles[silicon] * 60.083, 46.53, 1.e-12, "g");
    requireSimulationNear(failures, "All Fe reported as FeO", budget.balanceWithFerrousIronMoles, 0., 1.e-14, "mol");
    requireSimulationNear(failures, "Fe2O3 consumes another half O per Fe", budget.balanceWithFerricIronMoles,
                          -0.05873837759590223, 1.e-14, "mol");
    glass[hydrogen] = .002016;
    glass[carbon] = .012011;
    glass[oxygen] += 3.04 * .015999;
    const auto wet = oxygenBudget(oxideAmounts(glass).value()).value();
    requireSimulationNear(failures, "Dissolved equivalents", wet.dissolvedEquivalentsMoles, 3., 1.e-14, "mol");
    requireSimulationNear(failures, "Surplus with FeO", wet.balanceWithFerrousIronMoles, .04, 1.e-14, "mol");
    requireSimulationCondition(failures, wet.balanceWithFerricIronMoles < 0., "Both endpoints use the same oxygen");
    glass[sulfur] = .02 * kilogramsPerMole[sulfur];
    const auto sulfurBudget = oxygenBudget(oxideAmounts(glass).value()).value();
    requireSimulationNear(failures, "One oxygen displaced per sulfide",
                          sulfurBudget.balanceWithFerrousIronAndSulfideMoles, .06, 1.e-14, "mol");
    requireSimulationNear(failures, "Three extra oxygen atoms per sulfate equivalent",
                          sulfurBudget.balanceWithFerrousIronAndSulfateMoles, -.02, 1.e-14, "mol");
    requireSimulationCondition(failures, sulfurBudget.availableMoles == wet.availableMoles,
                               "Sulfur endpoints preserve the stock");
    glass[oxygen] = 0.;
    const auto dry = oxideAmounts(glass).value();
    requireSimulationCondition(
        failures, oxygenBudget(dry)->balanceWithFerrousIronMoles < 0. && elementMasses(dry)->at(oxygen) == 0.,
        "Oxygen deficit creates no oxygen");
    for (std::size_t index = 0; index < glass.size(); ++index) {
        glass[index] = std::ldexp(1., -static_cast<int>(index * 3));
    }
    const auto restored = elementMasses(oxideAmounts(glass).value()).value();
    for (std::size_t index = 0; index < glass.size(); ++index) {
        requireSimulationNear(failures, elementNames[index], restored[index], glass[index], 5.e-16 * glass[index],
                              "kg");
    }
    for (double invalid : {-1., std::numeric_limits<double>::quiet_NaN(), std::numeric_limits<double>::max()}) {
        glass[uranium] = invalid;
        requireSimulationCondition(failures, !oxideAmounts(glass), "Reject invalid or overflowing trace stock");
    }
}

void checkReference(int& failures) {
    using namespace atmosphere;
    // One mole of water-gas shift, with gaseous water. Chase (1998) independently
    // tabulates -393.52 - (-110.53 - 241.83) kJ/mol at 298.15 K.
    std::array<double, gasCount> reactants{}, products{};
    reactants[water] = reactants[carbonMonoxide] = 1.;
    products[molecularHydrogen] = products[carbonDioxide] = 1.;
    const auto before = gasElements(reactants, 1.);
    const auto after = gasElements(products, 1.);
    requireSimulationCondition(failures, before == after && before[chemistry::oxygen] == .031998,
                               "Water-gas shift conserves every element");
    const double input = standardFormationEnthalpyJoules(reactants).value();
    const double output = standardFormationEnthalpyJoules(products).value();
    requireSimulationNear(failures, "Water-gas shift", output - input, -41160., 15., "J");
    const auto shifted = [](double energy, const chemistry::ElementMasses& elements) {
        return energy + 1.e6 * elements[chemistry::oxygen];
    };
    requireSimulationNear(failures, "Changing the O datum on both sides cancels",
                          shifted(output, after) - shifted(input, before), output - input, 1.e-9, "J");
    std::array<double, gasCount> elements{};
    elements[molecularOxygen] = elements[molecularNitrogen] = elements[molecularHydrogen] = 1.;
    requireSimulationCondition(failures, standardFormationEnthalpyJoules(elements) == 0.,
                               "H2, O2 and N2 are in their standard states");
    elements[molecularOxygen] = -1.;
    requireSimulationCondition(failures, !standardFormationEnthalpyJoules(elements),
                               "Reject negative O2 even at zero reference");
    elements[molecularOxygen] = std::numeric_limits<double>::infinity();
    requireSimulationCondition(failures, !standardFormationEnthalpyJoules(elements), "Reject nonfinite gas");
}

} // namespace

int runFormationChemistryTests() {
    int failures = 0;
    checkOxides(failures);
    checkReference(failures);
    return failures;
}

} // namespace derivean::simulation::test
