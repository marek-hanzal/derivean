#include "MaterialTransferChecks.hpp"
#include "SettledProfileChecks.hpp"
#include "SilicateEnergyChecks.hpp"
#include "SimulationTestSupport.hpp"
#include "formation/fn/BuildPreImpactState.hpp"
#include "magma/fn/LocalSilicate.hpp"
#include "magma/fn/ReferenceSilicate.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet/fn/AssemblePlanet.hpp"
#include "planet/fn/SolvePlanetInterior.hpp"
#include "silicate-stock/fn/LocalState.hpp"
#include "world-balance/fn/Quantities.hpp"
#include "world-grid/fn/WorldGrid.hpp"
#include "world-material/fn/Inventory.hpp"
#include "world-volume/fn/Volume.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>

namespace derivean::simulation::test {

namespace {

void checkReferenceSilicate(int& failures, double specificEnthalpy, double expectedTemperature, double expectedMelt) {
    constexpr double massKilograms = 5.0;
    const auto cell = magma::evaluateReferenceSilicate(massKilograms, specificEnthalpy * massKilograms);
    requireSimulationCondition(failures, cell.has_value(), "Finite mass and reference enthalpy");
    if (cell) {
        requireSimulationNear(failures, "Temperature from enthalpy", cell->potentialTemperatureKelvin,
                              expectedTemperature, 1.0e-9, "K");
        requireSimulationNear(failures, "Equilibrium melt fraction", cell->meltFraction, expectedMelt, 1.0e-12, "1");
    }
}

void checkPressureMelting(int& failures) {
    const auto base = magma::meltingInterval(140e9);
    requireSimulationNear(failures, "Deep solidus", base.value().solidusKelvin, 4186.822, 1e-6, "K");
    // All fitted slopes are below 150 K/GPa. Across two pascals allow 0.4 microkelvin.
    for (double pressure : {2.7e9, 5.e9, 22.5e9, 36.e9, 61.e9, 112.e9, 135.e9}) {
        const auto lower = magma::meltingInterval(pressure - 1.).value();
        const auto upper = magma::meltingInterval(pressure + 1.).value();
        requireSimulationNear(failures, "Continuous solidus", lower.solidusKelvin, upper.solidusKelvin, 4.e-7, "K");
        requireSimulationNear(failures, "Continuous liquidus", lower.liquidusKelvin, upper.liquidusKelvin, 4.e-7, "K");
        // Even at the liquidus a pressure increment cannot freeze a macroscopic fraction.
        const auto next = magma::equilibrateSilicate(upper, lower.liquidusKelvin, 1.);
        requireSimulationNear(failures, "Melt across pressure join", next.meltFraction, 1., 1.e-9, "1");
    }
    const auto first = magma::meltingInterval(36.e9).value();
    const auto second = magma::meltingInterval(61.e9).value();
    // Fiquet et al. (2010), p.1517. These are calibration knots, not independent validation.
    requireSimulationNear(failures, "36 GPa solidus", first.solidusKelvin, 2800., 1.e-8, "K");
    requireSimulationNear(failures, "36 GPa liquidus", first.liquidusKelvin, 3850., 1.e-8, "K");
    requireSimulationNear(failures, "61 GPa solidus", second.solidusKelvin, 3050., 1.e-8, "K");
    requireSimulationNear(failures, "61 GPa liquidus", second.liquidusKelvin, 4200., 1.e-8, "K");
    // Independent check, Andrault et al. (2011) chondritic solidus, different composition.
    requireSimulationNear(failures, "135 GPa solidus", magma::meltingInterval(135.e9)->solidusKelvin, 4150., 150., "K");
    requireSimulationCondition(failures, !magma::meltingInterval(-1) && !magma::meltingInterval(140e9 + 1),
                               "Reject extrapolation beyond peridotite pressure data");
    // Freezing half of the liquid releases 200 kJ/kg, raising temperature by 200 K.
    const auto partial = magma::equilibrateSilicate({1800, 2200}, 1800, 1.0);
    requireSimulationNear(failures, "Local phase", partial.meltFraction, 0.5, 1e-12, "1");
    requireSimulationNear(failures, "Latent heat", partial.temperatureKelvin, 2000, 1e-9, "K");
    requireSimulationCondition(failures,
                               magma::equilibrateSilicate(*base, 3000, 1).meltFraction == 0 &&
                                   magma::equilibrateSilicate(*base, 6000, 0).meltFraction == 1,
                               "Local phase limits");
}

void checkLocalDeposits(int& failures, const magma::SettledSilicates& settled, const planet::PlanetAssembly& assembly) {
    const auto& grid = *assembly.grid;
    const auto& layers = assembly.materials->magmaOcean.layers;
    if (grid.panelWidth != settled.panelWidth || settled.deposits.size() != layers.size() * grid.totalCellCount) {
        requireSimulationCondition(failures, false, "Every settled deposit has one world volume");
        return;
    }
    for (std::size_t depth = 0; depth < layers.size(); ++depth) {
        for (std::uint32_t column = 0; column < grid.totalCellCount; ++column) {
            const auto address = world::columnAddress(grid, layers[depth].radialIndex, column);
            const auto view = world::materialAt(*assembly.materials->inventory, address);
            const auto& deposit = settled.deposits[depth * grid.totalCellCount + column];
            const auto& shell = layers[depth].shell;
            const auto phase = magma::readSilicate(deposit.massKilograms, deposit.enthalpyJoules, shell,
                                                   settled.profile.referencePotentialTemperatureKelvin,
                                                   *magma::meltingInterval(shell.samplePressurePascals));
            const auto dry = magma::silicateAtPressure(shell.samplePressurePascals, phase->temperatureKelvin);
            const auto fractions =
                magma::silicateFractions(assembly.materials->inventory->compositions.at(depth == 0 ? column + 1 : 0));
            const auto expected = world::makeBalance(
                deposit.massKilograms,
                deposit.massKilograms * (dry->internalEnergyJoulesPerKilogram + magma::formationOffset(*fractions)));
            if (view.portions.size() != 1 || view.portions.front().balance != expected) {
                requireSimulationCondition(failures, false, "Each deposit retains its local mass and heat");
                return;
            }
        }
    }
}

} // namespace

int runMagmaMaterialTests() {
    int failures = 0;
    checkPressureMelting(failures);
    checkSilicateEnergy(failures);
    // Independent points on either side of the phase interval and at both boundaries.
    checkReferenceSilicate(failures, -100000.0, 1293.811, 0.0);
    checkReferenceSilicate(failures, 0.0, 1393.811, 0.0);
    checkReferenceSilicate(failures, 510343.0, 1704.154, 0.5);
    checkReferenceSilicate(failures, 1020686.0, 2014.497, 1.0);
    checkReferenceSilicate(failures, 4302677.21, 3600.0, 1.0);
    requireSimulationCondition(failures,
                               !magma::evaluateReferenceSilicate(0.0, 10.0) &&
                                   !magma::evaluateReferenceSilicate(1.0, -2.0e6) &&
                                   !magma::evaluateReferenceSilicate(1.0, std::numeric_limits<double>::quiet_NaN()),
                               "Reject zero mass, negative absolute temperature and invalid enthalpy");
    return failures;
}

int runMagmaOceanTests() {
    int failures = 0;
    const auto history = formation::buildPreImpactState(42, 5.9722e24);
    const auto solution = history ? planet::solvePlanetInterior(*history, 6) : std::nullopt;
    if (!solution) {
        requireSimulationCondition(failures, false, "Solve the coupled planet radius and gas partition");
        return failures;
    }
    const auto assembly = planet::assemblePlanet(*solution);
    if (!assembly) {
        requireSimulationCondition(failures, false, "Missing initial silicate inventory");
        return failures;
    }
    checkSettledProfile(failures, *assembly);
    checkLocalDeposits(failures, solution->silicates, *assembly);
    checkMaterialTransfer(failures, *assembly, solution->silicates.inheritedElements, 0,
                          assembly->materials->magmaOcean.layers.at(1).radialIndex);
    const auto& grid = *assembly->grid;
    const auto& materials = assembly->materials;
    const auto& ocean = materials->magmaOcean;
    const auto& gas = materials->atmosphere.elements;
    const auto& core = materials->liquidCore.elements;
    const double gasMass = std::accumulate(gas.begin(), gas.end(), 0.0);
    const double coreMass = std::accumulate(core.begin(), core.end(), 0.0);
    const double retainedMass = 4.0301e24 - gasMass;
    for (std::size_t index = 0; index < ocean.elements.size(); ++index) {
        const double silicate = history->target.silicateElements[index] + history->impactor.silicateElements[index];
        const double metal = history->target.metalElements[index] + history->impactor.metalElements[index];
        requireSimulationNear(failures, chemistry::elementNames[index], ocean.elements[index] + gas[index], silicate,
                              1e-11 * silicate, "kg");
        requireSimulationCondition(failures, core[index] == metal, "Metal inventory preserved across the origin");
    }
    bool valid = ocean.cells.size() == grid.totalCellCount;
    double netForce = 0.0;
    double absoluteForce = 0.0;
    double totalMass = 0.0;
    const auto& firstLayer = ocean.layers.front();
    double maximumDensityChange = 0.;
    double totalInternalEnergy = 0.0;
    for (std::size_t index = 0; index < ocean.cells.size(); ++index) {
        const auto& cell = ocean.cells[index];
        totalMass += cell.silicateMassKilograms;
        totalInternalEnergy += cell.internalEnergyJoules;
        const auto& upper = firstLayer.cells[index];
        const auto address = world::columnAddress(grid, firstLayer.radialIndex, index);
        const auto topMass =
            world::massKilograms(world::materialAt(*materials->inventory, address).portions.front().balance);
        const double force = cell.upperLayerBuoyancyMetersPerSecondSquared * topMass;
        maximumDensityChange = std::max(maximumDensityChange, std::abs(upper.densityAnomalyKilogramsPerCubicMeter));
        netForce += force;
        absoluteForce += std::abs(force);
        valid &=
            std::abs(std::accumulate(cell.elements.begin(), cell.elements.end(), 0.0) / cell.silicateMassKilograms -
                     1.0) < 1e-13 &&
            std::abs(topMass / world::volumeCubicMeters(grid, address) / upper.bulkDensityKilogramsPerCubicMeter - 1.) <
                1.e-12;
    }
    requireSimulationCondition(failures, valid && maximumDensityChange > 0.,
                               "Local volume and composition close under nonuniform impact heating");
    requireSimulationNear(failures, "Silicate mass", totalMass / retainedMass, 1.0, 1.0e-11, "relative");
    requireSimulationNear(failures, "Liquid core", coreMass / 1.9421e24, 1.0, 1.0e-12, "relative");
    requireSimulationNear(failures, "Planet mass", (coreMass + totalMass + gasMass) / 5.9722e24, 1.0, 1.0e-11,
                          "relative");
    const auto& budget = solution->impactBudget;
    double originalMass = retainedMass;
    double exchanged = 0.;
    for (const auto& column : materials->atmosphere.columns) {
        originalMass += column.massFromRockKilograms;
        exchanged += column.energyFromRockJoules;
    }
    const double deposited = totalInternalEnergy - ocean.assemblyReferenceChangeJoules + exchanged -
                             originalMass * budget.inheritedEnthalpyJoulesPerKilogram;
    requireSimulationNear(failures, "Heat deposited once", deposited / budget.mantleHeatingJoules, 1.0, 1e-11,
                          "relative");
    requireSimulationNear(failures, "Lateral buoyancy has no uniform component", netForce / absoluteForce, 0.0, 1e-11,
                          "relative");

    // Reverse the contact normal without changing any other input. The first
    // moment of heating reverses, while the global energy is invariant.
    auto reversed = *history;
    reversed.contactNormal = math::scaleVector(history->contactNormal, -1.0);
    const auto rotated = planet::solvePlanetInterior(reversed, 6);
    const auto opposite = rotated ? planet::assemblePlanet(*rotated) : std::nullopt;
    if (!opposite) {
        requireSimulationCondition(failures, false, "Reversed impact direction");
        return failures;
    }
    const auto& other = opposite->materials->magmaOcean;
    requireSimulationNear(failures, "Rotated contact energy", other.internalEnergyJoules / totalInternalEnergy, 1.0,
                          1e-11, "relative");
    double moment = 0.0;
    for (std::size_t index = 0; index < ocean.cells.size(); ++index) {
        const double cosine = math::computeDotProduct(grid.cellDirections[index], history->contactNormal);
        moment += cosine * (ocean.cells[index].internalEnergyJoules - other.cells[index].internalEnergyJoules);
    }
    requireSimulationCondition(failures, moment > 0.0, "Heating follows the impact orientation");
    return failures;
}

} // namespace derivean::simulation::test
