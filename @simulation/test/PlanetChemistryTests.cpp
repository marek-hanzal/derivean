#include "SimulationTestSupport.hpp"
#include "formation/fn/BuildPreImpactState.hpp"
#include "planet-probe/fn/PortionOxygen.hpp"
#include "planet/fn/AssemblePlanet.hpp"
#include "planet/fn/ChemicalBalance.hpp"
#include "planet/fn/SolvePlanetInterior.hpp"

namespace derivean::simulation::test {

int runPlanetChemistryTests() {
    int failures = 0;
    const auto history = formation::buildPreImpactState(42, 5.9722e24).value();
    auto solution = planet::solvePlanetInterior(history).value();
    const auto assembly = planet::assemblePlanet(solution, 3).value();
    const auto& original = *assembly.materials;
    const auto balance = planet::chemicalBalance(original).value();
    const auto& recipe = original.inventory->compositions.front();
    const auto local = planet::portionOxygenPerKilogram(magma::retainedSilicateIdentity(), recipe).value();
    requireSimulationNear(failures, "Homogeneous source and one kilogram agree",
                          balance.oxygen.balanceWithFerrousIronMoles / original.magmaOcean.silicateMassKilograms,
                          local.balanceWithFerrousIronMoles, 1.e-12, "mol/kg");
    requireSimulationCondition(failures,
                               balance.gas[chemistry::oxygen] > 0. && balance.standardGasFormationEnthalpyJoules < 0. &&
                                   !planet::portionOxygenPerKilogram({"unidentified", 1}, recipe),
                               "Separate gas reference and no oxide assumption outside the silicate law");
    const world::MaterialComposition magnesiumRich{{{"magnesium", .75}, {"oxygen", .25}}};
    const auto other = planet::portionOxygenPerKilogram(magma::retainedSilicateIdentity(), magnesiumRich);
    requireSimulationCondition(failures,
                               other && other->balanceWithFerrousIronMoles < 0. &&
                                   other->balanceWithFerrousIronMoles == other->balanceWithFerricIronMoles,
                               "A different local recipe uses its own oxygen and iron");
    auto changed = original;
    changed.atmosphere.columns.front().gasMoles[atmosphere::molecularOxygen] = 0.;
    requireSimulationCondition(failures, !planet::chemicalBalance(changed), "Lost gas species despite intact totals");
    changed = original;
    changed.atmosphere.elements[chemistry::nitrogen] *= .99;
    requireSimulationCondition(failures, !planet::chemicalBalance(changed), "Disagreeing gas elements");
    changed = original;
    changed.liquidCore.elements[chemistry::oxygen] *= 1.01;
    requireSimulationCondition(failures, !planet::chemicalBalance(changed), "Changed metal");
    changed = original;
    changed.preImpact.impactor.massKilograms *= .99;
    requireSimulationCondition(failures, !planet::chemicalBalance(changed), "Damaged precursor mass");
    auto& rock = solution.retainedSilicate;
    rock[chemistry::thorium] += rock[chemistry::uranium];
    rock[chemistry::uranium] = 0.;
    requireSimulationCondition(failures, !planet::assemblePlanet(solution, 3),
                               "Equal-mass substitution of a trace element cannot publish a planet");
    return failures;
}

} // namespace derivean::simulation::test
