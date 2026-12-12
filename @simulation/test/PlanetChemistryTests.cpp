#include "SimulationTestSupport.hpp"
#include "equilibrium/fn/Equilibrate.hpp"
#include "formation/fn/BuildPreImpactState.hpp"
#include "planet-probe/fn/PortionOxygen.hpp"
#include "planet-probe/fn/SilicateProfile.hpp"
#include "planet/fn/AssemblePlanet.hpp"
#include "planet/fn/ChemicalBalance.hpp"
#include "planet/fn/SolvePlanetInterior.hpp"
#include "pyrolite/fn/LiquidState.hpp"
#include "world-balance/fn/Quantities.hpp"
#include "world-body/fn/Placement.hpp"
#include "world-volume/fn/Volume.hpp"

namespace derivean::simulation::test {

namespace {

void checkLiquidProfile(int& failures, const planet::PlanetMaterials& materials) {
    const auto& layer = materials.magmaOcean.layers.front();
    const auto& inventory = *materials.inventory;
    const auto address = world::columnAddress(*inventory.grid, layer.radialIndex, 0);
    const auto view = world::materialAt(inventory, address);
    const auto profile =
        planet::silicateProfile(view, 0, layer.shell, materials.magmaOcean.referencePotentialTemperatureKelvin);
    requireSimulationCondition(failures, profile && profile->storedDensityKilogramsPerCubicMeter,
                               "Seed 42, first silicate layer, cell 0 requires a stored density");
    if (!profile || !profile->storedDensityKilogramsPerCubicMeter) {
        return;
    }
    const auto& reading = *profile;
    const double volume = world::volumeCubicMeters(*inventory.grid, address);
    const double mass = world::massKilograms(view.portions.front().balance);
    requireSimulationNear(failures, "Density from stored volume", *reading.storedDensityKilogramsPerCubicMeter,
                          mass / volume, 1.e-10, "kg/m³");
    requireSimulationCondition(failures,
                               reading.response.liquidViscosityPascalSeconds &&
                                   reading.response.extrapolatedLiquidViscosity && reading.homogeneousLiquid,
                               "Hot liquid reports its calibration limits");
    auto unknownRecipe = view.portions.front();
    unknownRecipe.composition = static_cast<decltype(unknownRecipe.composition)>(inventory.compositions.size());
    auto missing = view;
    missing.portions = {&unknownRecipe, 1};
    const auto incomplete =
        planet::silicateProfile(missing, 0, layer.shell, materials.magmaOcean.referencePotentialTemperatureKelvin);
    requireSimulationCondition(failures, incomplete && !incomplete->response.liquidViscosityPascalSeconds,
                               "Missing liquid composition cannot supply viscosity");
    if (!reading.homogeneousLiquid) {
        return;
    }
    // A fixed-composition endmember with a 1 kg/mol formula unit. Only the numerical
    // volume-energy closure is under test. No phase competition or formation enthalpy.
    const auto fractions = magma::silicateFractions(inventory.compositions.at(view.portions.front().composition));
    requireSimulationCondition(failures, fractions.has_value(), "Seed 42, cell 0 requires a liquid recipe");
    if (!fractions) {
        return;
    }
    equilibrium::Amounts formula{}, amounts{};
    for (std::size_t element = 0; element < formula.size(); ++element) {
        formula[element] = (*fractions)[element] / chemistry::kilogramsPerMole[element];
        amounts[element] = formula[element] * mass;
    }
    const std::array species{equilibrium::Species{formula, 9}};
    const equilibrium::Model model{
        species, [](double pressure, double temperature, std::span<equilibrium::MolarState> states) {
            const auto liquid = pyrolite::liquidAtPressureTemperature(pressure, temperature);
            if (!liquid) {
                return false;
            }
            states.front() = {liquid->relativeEnthalpyJoulesPerKilogram -
                                  temperature * liquid->relativeEntropyJoulesPerKilogramKelvin,
                              1. / liquid->densityKilogramsPerCubicMeter,
                              liquid->relativeInternalEnergyJoulesPerKilogram};
            return true;
        }};
    const auto& liquid = *reading.homogeneousLiquid;
    const auto result =
        equilibrium::solveAtVolumeEnergy(model, amounts, mass / liquid.densityKilogramsPerCubicMeter,
                                         mass * liquid.relativeInternalEnergyJoulesPerKilogram,
                                         1.1 * reading.samplePressurePascals, .99 * reading.phase.temperatureKelvin);
    requireSimulationCondition(failures, result && result->phases.size() == 1 && result->phases[0].phase == 9,
                               "Liquid volume and energy close with a real composition");
    if (result) {
        requireSimulationNear(failures, "Mass recovered from atom amounts", result->massKilograms, mass, mass * 1.e-11,
                              "kg");
        requireSimulationNear(failures, "Recovered pressure", result->pressurePascals, reading.samplePressurePascals,
                              1., "Pa");
        requireSimulationNear(failures, "Recovered temperature", result->temperatureKelvin,
                              reading.phase.temperatureKelvin, 1.e-6, "K");
    }
}

void checkCoverage(int& failures, const planet::PlanetMaterials& original) {
    auto candidate = original;
    const auto& grid = *original.inventory->grid;
    const auto source = world::columnAddress(grid, original.magmaOcean.layers.front().radialIndex, 0);
    const auto view = world::materialAt(*original.inventory, source);
    world::MaterialContribution extra{world::definitionAt(view, 0).identity, view.portions.front()};
    extra.portion.identifier = 0;
    const world::VolumeAddress center{world::centerBlock, {1, 1, 1}};
    const auto outside = world::columnAddress(grid, source.root[2] + 1, 0);
    for (const auto& address : {outside, center}) {
        auto stock = std::make_shared<world::MaterialInventory>(*original.inventory);
        candidate.inventory = stock;
        requireSimulationCondition(failures,
                                   world::assignMaterial(*stock, address, std::span(&extra, 1)) &&
                                       !planet::chemicalBalanceAfterRefresh(candidate) &&
                                       !planet::chemicalBalance(candidate),
                                   "A portion outside the pressure layers cannot escape the inventory balance");
    }
    auto stock = std::make_shared<world::MaterialInventory>(*original.inventory);
    candidate.inventory = stock;
    world::MovingPart moving{{extra}, {{}, {}, {}, {{{}, 1., {{0}}}}}, {1., {}}, {}};
    requireSimulationCondition(failures,
                               world::assignMaterial(*stock, center, {}) && world::assignPart(*stock, {8, 2}, moving) &&
                                   !planet::chemicalBalanceAfterRefresh(candidate) &&
                                   !planet::chemicalBalance(candidate),
                               "A moving owner cannot escape the inventory balance");
    stock = std::make_shared<world::MaterialInventory>(*original.inventory);
    candidate.inventory = stock;
    stock->compositions.front().massFractions = {{"iron", 1.}};
    requireSimulationCondition(failures, !planet::chemicalBalance(candidate),
                               "Stale readings cannot authorize saving a changed recipe");
}

} // namespace

int runPlanetChemistryTests() {
    int failures = 0;
    const auto history = formation::buildPreImpactState(42, 5.9722e24).value();
    auto solution = planet::solvePlanetInterior(history, 3).value();
    const auto assembly = planet::assemblePlanet(solution, 3).value();
    const auto& original = *assembly.materials;
    checkCoverage(failures, original);
    checkLiquidProfile(failures, original);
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
