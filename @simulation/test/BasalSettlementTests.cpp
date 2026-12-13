#include "SimulationTestSupport.hpp"
#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include "hydrostatics/fn/Hydrostatics.hpp"
#include "mantle-transport/fn/BuildMantleNetwork.hpp"
#include "mantle-transport/fn/SettleCirculation.hpp"
#include "planet-material/fn/InitialInventory.hpp"
#include "planet/constant/PlanetConstants.hpp"
#include "world-balance/fn/Quantities.hpp"
#include "world-flux/fn/UniformTransport.hpp"
#include "world-grid/fn/WorldGrid.hpp"
#include "world-material/fn/Inventory.hpp"
#include "world-volume/fn/Volume.hpp"

#include <array>
#include <limits>
#include <stdexcept>

namespace derivean::simulation::test {
namespace {

using Counts = std::vector<world::QuantityCount>;
constexpr world::QuantityCount kilogram = world::UnsignedCount{1} << static_cast<unsigned>(world::massFractionBits);

void checkReferences(int& failures) {
    const auto grid = world::buildWorldGrid(7, planet::referenceRadiiMeters, planet::planetReferenceRadiusMeters);
    const auto inventory = planet::makeInitialInventory(grid, 42).value();
    auto profile = planet::deriveHydrostaticProfile(inventory).value();
    const auto network = planet::buildMantleNetwork(*grid, profile);
    if (!network) {
        throw std::runtime_error("Missing mantle network for the reference planet");
    }
    const auto matches = [&](const Counts& reference, unsigned layer) {
        if (reference.size() != grid->totalCellCount) {
            return false;
        }
        for (unsigned cell = 0; cell < reference.size(); ++cell) {
            const auto address = world::columnAddress(*grid, grid->transitionIntervals + layer, cell);
            const auto view = world::materialAt(inventory, address);
            if (view.portions.size() != 1 || reference[cell] != view.portions.front().balance.mass) {
                return false;
            }
        }
        return true;
    };
    requireSimulationCondition(
        failures, matches(network->referenceBasalMassCounts, 2) && matches(network->referenceSurfaceMassCounts, 3),
        "Both exact reference arrays match all seeded inventory columns");
    const auto& basal = profile.shells.at(3);
    const auto& surface = profile.shells.at(4);
    requireSimulationCondition(
        failures,
        network->basalDensityKilogramsPerCubicMeter == basal.referenceDensityKilogramsPerCubicMeter &&
            network->densityKilogramsPerCubicMeter == surface.referenceDensityKilogramsPerCubicMeter,
        "Density comes from inside each layer");
    // Equation (2) of Seager et al. (2007). Allow rounding of the two divisions.
    const double radius = grid->planetRadiusMeters * 63. / 64.;
    const double expectedGravity = gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared *
                                   basal.outerEnclosedMassKilograms / radius / radius;
    requireSimulationNear(failures, "Gravity at the shared rock interface", network->basalGravityMetersPerSecondSquared,
                          expectedGravity, 4. * std::numeric_limits<double>::epsilon() * expectedGravity, "m/s^2");

    profile.shells[3].referenceDensityKilogramsPerCubicMeter = surface.referenceDensityKilogramsPerCubicMeter;
    const auto neutral = planet::buildMantleNetwork(*grid, profile);
    requireSimulationCondition(
        failures, neutral && neutral->basalDensityKilogramsPerCubicMeter == neutral->densityKilogramsPerCubicMeter,
        "Equal reference densities need no singular density contrast");
    profile.shells[3].referenceDensityKilogramsPerCubicMeter = std::numeric_limits<double>::infinity();
    requireSimulationCondition(failures, !planet::buildMantleNetwork(*grid, profile), "Reject infinite basal density");
}

void checkSettlement(int& failures) {
    // Three columns in a row. In each layer the middle stock can send across both edges.
    planet::MantleNetwork network;
    network.densityKilogramsPerCubicMeter = 2.;
    network.basalDensityKilogramsPerCubicMeter = 3.;
    network.referenceSurfaceMassCounts.resize(3);
    network.referenceBasalMassCounts.resize(3);
    network.edges = {{0, 1, 1, 0}, {1, 2, 1, 0}};
    network.faces = {{0, 1}, {1, 2}, {3, 4}, {4, 5}, {6, 7}, {7, 8}, {9, 10}, {10, 11}, {0, 3},
                     {1, 4}, {2, 5}, {3, 6}, {4, 7}, {5, 8}, {6, 9}, {7, 10}, {8, 11}};
    planet::MantleWorkspace workspace;
    planet::MantleFlow flow;
    std::array<double, 12> masses;
    masses.fill(4.);
    std::array<double, 6> rates{};
    const auto settle = [&](planet::MantleFlow* record) {
        return planet::settleCirculation(network, masses, rates, 2., workspace, record);
    };

    for (const int direction : {-1, 1}) {
        workspace.basalKilograms = {4. * direction, 0.};
        workspace.surfaceKilograms = {0., -4. * direction};
        const auto half = direction * 2 * kilogram;
        Counts expected(network.faces.size());
        expected[4] = half;
        expected[7] = -half;
        requireSimulationCondition(failures,
                                   settle(&flow) && workspace.faceMassCounts == expected &&
                                       flow.basalTransfers == Counts{half, 0} &&
                                       flow.surfaceTransfers == Counts{0, -half},
                                   "Two independent 4 kg demands move 2 kg each with signed edge orientation");
    }

    // One 4 kg ring opposes both adjustments. The two donors with 8 kg
    // opening mass each have 8 kg demand. Both other corners have 4 of each.
    rates[4] = 1.;
    masses[6] = masses[10] = 8.;
    workspace.basalKilograms = {4., 0.};
    workspace.surfaceKilograms = {-4., 0.};
    Counts radial(network.faces.size());
    radial[14] = 2 * kilogram;
    radial[15] = -2 * kilogram;
    requireSimulationCondition(failures,
                               settle(&flow) && workspace.faceMassCounts == radial &&
                                   flow.basalTransfers == Counts{2 * kilogram, 0} &&
                                   flow.surfaceTransfers == Counts{-2 * kilogram, 0},
                               "Opposing 2 kg adjustments cancel both lateral legs after sharing capacity");

    // Each middle donor has a 3 kg joint budget. Standalone capacities
    // of 8/3 and 2 kg divide it 4:3, so each ring takes 6/7 kg and the
    // adjustment takes 9/7 kg. Rounding both rings up can leave one less
    // count for the last request. The sum may never exceed 3 kg.
    masses.fill(4.);
    rates[5] = -1.;
    workspace.basalKilograms = {0., 4.};
    if (!settle(&flow)) {
        throw std::runtime_error("Rejected mixed circulation and adjustment");
    }
    const auto ring = workspace.faceMassCounts[14];
    const auto adjustment = flow.basalTransfers[1];
    const auto gross = 2 * ring + adjustment;
    requireSimulationCondition(failures, gross <= 3 * kilogram && gross >= 3 * kilogram - 2,
                               "Two rounded rings and one adjustment respect the 3 kg shared budget");
    // Up to one count for each rounded ring and one for the joint remainder.
    requireSimulationNear(failures, "4 kg stock with 8 kg circulation and 4 kg adjustment",
                          world::massKilograms({.mass = adjustment}), 9. / 7., 3. / static_cast<double>(kilogram),
                          "kg");
    const Counts expected{0, 0, 0,    0,         -ring, ring + adjustment, ring - adjustment, -ring, 0, 0, 0, 0,
                          0, 0, ring, -2 * ring, ring};
    requireSimulationCondition(failures,
                               workspace.faceMassCounts == expected && flow.basalTransfers == Counts{0, adjustment} &&
                                   flow.surfaceTransfers == Counts{-adjustment, 0},
                               "Both reference-volume rings and lateral demands share the opening stocks");
    requireSimulationCondition(failures, settle(nullptr) && workspace.faceMassCounts == expected,
                               "Recording never changes admission");

    // 14 and 42 J/kg give integer heat changes even for sevenths of a kg.
    workspace.opening.assign(12, world::makeBalance(4., 56.).value());
    workspace.opening[7] = world::makeBalance(4., 168.).value();
    if (!world::transportUniformStocks(network.faces, workspace.faceMassCounts, workspace.opening, workspace.result,
                                       &flow.transfers)) {
        throw std::runtime_error("Rejected jointly admitted fluxes");
    }
    auto closing = workspace.opening;
    closing[6] = world::makeBalance(4., 80.).value();
    closing[7] = world::makeBalance(4., 66.).value();
    closing[8] = world::makeBalance(4., 134.).value();
    closing[9] = world::makeBalance(4., 74.).value();
    closing[10] = world::makeBalance(4., 38.).value();
    closing[7].mass -= adjustment;
    closing[8].mass += adjustment;
    closing[9].mass += adjustment;
    closing[10].mass -= adjustment;
    requireSimulationCondition(failures, workspace.result == closing,
                               "Only adjustments change local masses and heat follows each net face once");

    // Demand 2^50 turnovers on each of three paths from stock 7, the
    // sole limiting donor. Both adjacent rings and the basal request
    // travel from 7 to 6. Each group approaches 2 kg, the two rings
    // taking 1 kg each. The single remaining count stays at stock 7.
    constexpr double turns = 0x1p50;
    constexpr auto share = 2 * kilogram - 1;
    rates = {0., 0., -turns, 0., turns, 0.};
    workspace.basalKilograms = {-4. * turns, 0.};
    workspace.surfaceKilograms = {0., 0.};
    requireSimulationCondition(
        failures,
        settle(&flow) && flow.basalTransfers == Counts{-share, 0} && workspace.faceMassCounts[4] == 1 - 4 * kilogram &&
            world::transportUniformStocks(network.faces, workspace.faceMassCounts, workspace.opening,
                                          workspace.result) &&
            workspace.result[7].mass == 1 + 2 * kilogram && workspace.result[6].mass == 4 * kilogram + share,
        "Two stacked rings and basal outflow share all but one count without borrowing incoming mass");

    workspace.basalKilograms.clear();
    requireSimulationCondition(failures, settle(&flow) && flow.basalTransfers == Counts(2),
                               "Omitted basal requests leave no recorded adjustment from a previous step");
    for (const auto& invalid :
         {std::vector{1.}, std::vector{1., 2., 3.}, std::vector{0., std::numeric_limits<double>::quiet_NaN()},
          std::vector{std::numeric_limits<double>::infinity(), 0.}}) {
        workspace.basalKilograms = invalid;
        requireSimulationCondition(failures, !settle(nullptr), "Reject missing, extra or nonfinite basal demands");
    }
    rates.fill(0.);
    // A saturated outgoing request must leave positive opening mass even
    // when the binary64 projection has rounded up (20 kg minus two counts
    // projects to 20 kg, whose preceding value is four counts smaller).
    workspace.basalKilograms = {0x1p100, 0.};
    for (const auto opening :
         std::array<world::QuantityCount, 5>{1, 2, 4 * kilogram, 8 * kilogram, 20 * kilogram - 2}) {
        workspace.opening[6] = {.mass = opening, .internalEnergy = opening};
        masses[6] = world::massKilograms(workspace.opening[6]);
        if (!settle(&flow) || !world::transportUniformStocks(network.faces, workspace.faceMassCounts, workspace.opening,
                                                             workspace.result)) {
            throw std::runtime_error("Overdraft after saturation at 2^100 kg demand");
        }
        const auto retained = opening - flow.basalTransfers[0];
        requireSimulationCondition(
            failures,
            retained > 0 && retained <= 2 && workspace.result[6].mass == retained &&
                workspace.result[6].internalEnergy == retained,
            "An extreme demand leaves only the representable positive remainder, even for one-count stocks");
    }
    masses[6] = 0x1p80;
    workspace.basalKilograms = {0x1p80, 0.};
    requireSimulationCondition(failures, !settle(&flow), "Reject a basal transfer outside the signed count range");
}

} // namespace

int runBasalSettlementTests() {
    int failures{};
    checkReferences(failures);
    checkSettlement(failures);
    return failures;
}

} // namespace derivean::simulation::test
