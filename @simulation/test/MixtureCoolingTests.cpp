#include "MixtureCoolingTests.hpp"

#include "mixture-cooling/constant/ReferenceIronSilicateMixture.hpp"
#include "mixture-cooling/fn/BuildMixtureEnthalpyTable.hpp"
#include "mixture-cooling/fn/ComputeMixtureEnthalpy.hpp"
#include "mixture-cooling/fn/EquilibrateMixtureEnthalpy.hpp"
#include "mixture-cooling/fn/EvaluateMixtureCooling.hpp"

#include <array>
#include <cmath>
#include <cstdio>
#include <limits>

namespace derivean::simulation::test {

namespace {

bool verifiesPreparedMixtureEnthalpy() {
    using namespace mixtureCooling;
    using namespace materialEnthalpy;
    constexpr std::array firstMaterialBands{SolidHeatCapacityBand{100.0, 1.0}};
    const std::array materials{
        MaterialEnthalpyProperties{2.0, 3.0, {200.0, 200.0, 40.0}, firstMaterialBands},
        MaterialEnthalpyProperties{4.0, 6.0, {200.0, 200.0, 60.0}},
        MaterialEnthalpyProperties{1.0, 3.0, {300.0, 400.0, 100.0}},
    };
    const auto table = buildMixtureEnthalpyTable(materials, 50.0);
    if (!table) {
        return false;
    }

    constexpr std::array mixedMasses{1.0, 2.0, 0.0};
    constexpr std::array secondMaterialOnly{0.0, 2.0, 0.0};
    constexpr std::array thirdMaterialOnly{0.0, 0.0, 1.0};
    const auto check = [&](auto masses, double enthalpy, double temperature, double slope, double melt,
                           std::size_t hint) {
        const auto equilibrium = equilibrateMixtureEnthalpy(*table, masses, enthalpy, hint);
        return equilibrium && std::abs(equilibrium->temperatureKelvin - temperature) < 1e-12 &&
               std::abs(equilibrium->temperatureSlopeKelvinPerJoule - slope) < 1e-14 &&
               equilibrium->isothermalMeltFraction == melt;
    };

    // At 100 K the mixture has 450 J. At 200 K the coincident transitions add 40 + 2*60 J.
    // Exercise hints on either side of the plateau and reweigh its limits after a change of composition.
    const auto plateau = equilibrateMixtureEnthalpy(*table, mixedMasses, 1530.0, table->knots.size());
    if (!plateau) {
        return false;
    }
    return check(mixedMasses, 225.0, 75.0, 1.0 / 9.0, 0.0, plateau->upperEnthalpyKnotIndex) &&
           check(mixedMasses, 450.0, 100.0, 1.0 / 10.0, 1.0, plateau->upperEnthalpyKnotIndex) &&
           check(mixedMasses, 1450.0, 200.0, 0.0, 0.0, 0) &&
           check(mixedMasses, 1530.0, 200.0, 0.0, 0.5, table->knots.size()) &&
           check(mixedMasses, 1610.0, 200.0, 0.0, 1.0, 0) &&
           check(mixedMasses, 1640.0, 202.0, 1.0 / 15.0, 0.0, plateau->upperEnthalpyKnotIndex) &&
           check(mixedMasses, 6110.0, 500.0, 1.0 / 15.0, 1.0, 0) &&
           check(secondMaterialOnly, 1530.0, 217.5, 1.0 / 12.0, 0.0, plateau->upperEnthalpyKnotIndex) &&
           check(thirdMaterialOnly, 400.0, 350.0, 1.0 / 3.0, 0.0, 0) &&
           !equilibrateMixtureEnthalpy(*table, std::array{1.0, 2.0}, 1530.0) &&
           !equilibrateMixtureEnthalpy(*table, std::array{0.0, 0.0, 0.0}, 1530.0) &&
           !equilibrateMixtureEnthalpy(*table, std::array{1.0, -2.0, 0.0}, 1530.0) &&
           !buildMixtureEnthalpyTable(materials, 250.0);
}

bool rejectsUnrepresentableEnthalpy() {
    using namespace mixtureCooling;
    constexpr double largeFinite = std::numeric_limits<double>::max() / 2.0;
    constexpr std::array overflowingMaterial{
        materialEnthalpy::MaterialEnthalpyProperties{4.0, 4.0, {2.0, largeFinite, largeFinite}},
    };
    constexpr std::array materials{
        materialEnthalpy::MaterialEnthalpyProperties{1000.0, 1000.0, {1800.0, 1800.0, 400000.0}},
    };
    const auto table = buildMixtureEnthalpyTable(materials, 0.0);
    constexpr std::array largeMasses{1e303};
    return !buildMixtureEnthalpyTable(overflowingMaterial, 0.0) && table &&
           !equilibrateMixtureEnthalpy(*table, largeMasses, largeFinite, 0) &&
           !equilibrateMixtureEnthalpy(*table, largeMasses, largeFinite, table->knots.size());
}

} // namespace

int runMixtureCoolingTests() {
    using namespace mixtureCooling;
    int failures = 0;
    const auto expect = [&](bool passed, const char* message) {
        if (!passed) {
            ++failures;
            std::fprintf(stderr, "Mixture cooling: %s\n", message);
        }
    };
    expect(rejectsUnrepresentableEnthalpy(),
           "specific and weighted knot overflow is rejected with or without a search hint");
    const auto run = [](double heatRemovedJoules) {
        return evaluateMixtureCooling(referenceIronSilicateMixture, referenceMixtureInitialKelvin,
                                      referenceMixtureMinimumKelvin, heatRemovedJoules);
    };

    const auto initial = run(0.0);
    const auto early = run(100'000.0);
    const auto plateauStart = run(350'000.0);
    const auto plateauEnd = run(375'000.0);
    const auto afterIronSolidifies = run(400'000.0);
    const auto fullySolid = run(2'000'000.0);
    if (!initial || !early || !plateauStart || !plateauEnd || !afterIronSolidifies || !fullySolid) {
        expect(false, "reference sample evaluates at every requested extraction");
        return failures;
    }

    constexpr double ironMass = 910.0 / 3520.0;
    constexpr double silicateMass = 1.0 - ironMass;
    constexpr double ironMeltingKelvin = 1811.0;
    constexpr double ironFusionJoulesPerKilogram = 13'810.0 / 0.055845;
    constexpr double silicateMeltAtIronPlateau = (1811.0 - 1358.85) / (2053.15 - 1358.85);
    const double sensibleSlopeAboveIronMelting =
        ironMass * (46.632 / 0.055845) + silicateMass * (1000.0 + 400'000.0 / (2053.15 - 1358.85));
    const double removalAtIronPlateau = (2053.15 - ironMeltingKelvin) * sensibleSlopeAboveIronMelting;
    const double removalToFreezeIron = ironMass * ironFusionJoulesPerKilogram;
    const auto near = [](double actual, double expected) {
        return std::abs(actual - expected) < 1.0e-8;
    };

    expect(initial->temperatureKelvin == referenceMixtureInitialKelvin &&
               initial->constituents[0].meltFraction == 1.0 && initial->constituents[1].meltFraction == 1.0,
           "both components start fully molten at the lowest common liquid temperature");
    expect(early->constituents[0].meltFraction == 1.0 && early->constituents[1].meltFraction < 1.0 &&
               near(early->temperatureKelvin, 2053.15 - 100'000.0 / sensibleSlopeAboveIronMelting),
           "peridotite starts crystallizing while the iron remains fully molten");
    expect(plateauStart->temperatureKelvin == ironMeltingKelvin && plateauEnd->temperatureKelvin == ironMeltingKelvin &&
               near(plateauStart->constituents[0].meltFraction,
                    1.0 - (350'000.0 - removalAtIronPlateau) / removalToFreezeIron) &&
               near(plateauEnd->constituents[0].meltFraction,
                    1.0 - (375'000.0 - removalAtIronPlateau) / removalToFreezeIron) &&
               near(plateauStart->constituents[1].meltFraction, silicateMeltAtIronPlateau) &&
               plateauStart->constituents[1].meltFraction == plateauEnd->constituents[1].meltFraction &&
               plateauStart->sensibleHeatRemovedJoules == plateauEnd->sensibleHeatRemovedJoules &&
               near(plateauEnd->constituents[0].latentHeatReleasedJoules -
                        plateauStart->constituents[0].latentHeatReleasedJoules,
                    25'000.0),
           "iron freezes isothermally and accounts for all extra heat withdrawn across the plateau");
    expect(afterIronSolidifies->temperatureKelvin < ironMeltingKelvin &&
               afterIronSolidifies->constituents[0].meltFraction == 0.0 &&
               afterIronSolidifies->constituents[1].meltFraction > 0.0 &&
               near(afterIronSolidifies->constituents[0].latentHeatReleasedJoules, removalToFreezeIron),
           "iron finishes freezing before peridotite finishes");
    expect(fullySolid->temperatureKelvin == referenceMixtureMinimumKelvin &&
               fullySolid->constituents[0].meltFraction == 0.0 && fullySolid->constituents[1].meltFraction == 0.0 &&
               fullySolid->heatRemovedJoules == fullySolid->initialEnthalpyJoules &&
               fullySolid->remainingEnthalpyJoules == 0.0,
           "overlarge withdrawals stop at the fully solid endpoint");
    for (const auto* state : {&*initial, &*early, &*plateauStart, &*plateauEnd, &*afterIronSolidifies, &*fullySolid}) {
        expect(near(state->initialEnthalpyJoules - state->remainingEnthalpyJoules, state->heatRemovedJoules) &&
                   near(state->sensibleHeatRemovedJoules + state->latentHeatReleasedJoules, state->heatRemovedJoules) &&
                   near(state->constituents[0].massKilograms, ironMass) &&
                   near(state->constituents[1].massKilograms, silicateMass),
               "each constituent mass and both enthalpy ledgers close");
    }
    const std::array pureIron{MixtureConstituent{1.0, materialEnthalpy::referencePureIronEnthalpy}};
    constexpr double molarMass = materialEnthalpy::ironMolarMassKilogramsPerMole;
    expect(near(computeMixtureEnthalpyJoules(pureIron, {800.0, 0.0}, 0.0) * molarMass, 20'040.0) &&
               near(computeMixtureEnthalpyJoules(pureIron, {1350.0, 0.0}, 0.0) * molarMass, 44'657.0) &&
               near(computeMixtureEnthalpyJoules(pureIron, {1811.0, 0.0}, 0.0) * molarMass, 63'312.0),
           "solid iron enthalpy matches the Desai knots on a common zero-K reference");
    for (double temperature : {799.0, 800.0, 1100.0, 1350.0, 1500.0}) {
        const double enthalpy = computeMixtureEnthalpyJoules(pureIron, {temperature, 0.0}, 0.0);
        const auto equilibrium = equilibrateMixtureEnthalpy(pureIron, 0.0, enthalpy);
        expect(equilibrium && near(equilibrium->temperatureKelvin, temperature) &&
                   equilibrium->temperatureSlopeKelvinPerJoule > 0.0,
               "equilibrating enthalpy recovers temperatures across the solid heat capacity bands");
    }
    const auto atIsothermalSolidus = equilibrateMixtureEnthalpy(pureIron, 1811.0, 0.0);
    expect(atIsothermalSolidus && atIsothermalSolidus->temperatureKelvin == 1811.0 &&
               atIsothermalSolidus->isothermalMeltFraction == 0.0 &&
               atIsothermalSolidus->temperatureSlopeKelvinPerJoule == 0.0,
           "an enthalpy reference at the start of isothermal melting has zero temperature slope");
    const auto atColdReference = equilibrateMixtureEnthalpy(pureIron, 0.0, 0.0);
    expect(atColdReference && atColdReference->temperatureKelvin == 0.0 &&
               atColdReference->isothermalMeltFraction == 0.0 &&
               near(atColdReference->temperatureSlopeKelvinPerJoule,
                    1.0 / materialEnthalpy::referenceIronLowerSolidHeatCapacityBands.front()
                              .specificHeatJoulesPerKilogramKelvin),
           "zero enthalpy at the cold reference is fully solid with the first sensible-heat slope");
    auto ironWithoutLatentHeat = pureIron;
    ironWithoutLatentHeat.front().enthalpy.fusion.fusionEnthalpyJoulesPerKilogram = 0.0;
    const auto atDegenerateTransition = equilibrateMixtureEnthalpy(ironWithoutLatentHeat, 1811.0, 0.0);
    expect(atDegenerateTransition && atDegenerateTransition->temperatureKelvin == 1811.0 &&
               atDegenerateTransition->isothermalMeltFraction == 0.0 &&
               near(atDegenerateTransition->temperatureSlopeKelvinPerJoule,
                    1.0 / ironWithoutLatentHeat.front().enthalpy.liquidSpecificHeatJoulesPerKilogramKelvin),
           "a zero-width enthalpy transition starts solid and keeps the warmer-side sensible slope");
    expect(verifiesPreparedMixtureEnthalpy(),
           "the prepared table preserves slopes and plateau endpoints as hints and constituent masses change");
    return failures;
}

} // namespace derivean::simulation::test
