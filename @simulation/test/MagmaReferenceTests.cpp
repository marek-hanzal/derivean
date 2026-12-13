#include "SimulationTestSupport.hpp"
#include "hydrostatics/fn/Hydrostatics.hpp"
#include "hydrostatics/fn/ShellMasses.hpp"
#include "isostasy/fn/ReferenceIsostasy.hpp"
#include "mantle-transport/fn/BuildMantleNetwork.hpp"
#include "planet-material/fn/InitialInventory.hpp"
#include "planet/constant/PlanetConstants.hpp"
#include "thermal-history/fn/ThermalInterval.hpp"
#include "thermal-history/schema/ThermalHistory.hpp"
#include "world-balance/fn/Quantities.hpp"
#include "world-grid/fn/WorldGrid.hpp"
#include "world-material/fn/Inventory.hpp"
#include "world-volume/fn/Volume.hpp"

#include <array>
#include <limits>

namespace derivean::simulation::test {
namespace {

using world::QuantityCount;

world::MaterialBalance& stock(world::MaterialInventory& inventory, std::uint32_t layer, std::uint32_t cell) {
    const auto& grid = *inventory.grid;
    auto& block = world::writableBlock(inventory, world::columnAddress(grid, grid.transitionIntervals + layer, cell));
    const auto offset = cell % (grid.panelWidth * grid.panelWidth);
    return block.portions.at(block.ranges.at(offset).first).balance;
}

// Two distinct sources, with part of the transfer still in the rock. Only
// gross extraction changes the shell totals, even below one binary64 spacing.
void extract(world::MaterialInventory& inventory, const planet::MantleNetwork& network, std::uint32_t cell,
             world::MagmaAmount amount) {
    const auto& grid = *inventory.grid;
    auto& lower = stock(inventory, 2, cell);
    auto& upper = stock(inventory, 3, cell);
    lower.mass -= amount.mass;
    lower.internalEnergy -= amount.internalEnergy;
    upper.mass += amount.mass;
    upper.internalEnergy += amount.internalEnergy;
    inventory.magma.byCell.at(cell) = {amount, {amount.mass / 4, amount.internalEnergy / 4}};
    const auto kilograms = world::massKilograms({.mass = amount.mass});
    const auto shape = planet::isostaticColumn(planet::referenceIsostasy(grid, network),
                                               grid.cellAreasSquareMeters.at(cell), -kilograms, kilograms)
                           .value();
    inventory.basalDisplacementsMeters.at(cell) = shape.basalDisplacementMeters;
    inventory.surfaceDisplacementsMeters.at(cell) = shape.heightMeters;
}

void checkWideTransfer(int& failures, const world::WorldGrid& grid) {
    // The transfer takes both totals across 2^128. The larger one sits a
    // single count above a binary64 rounding tie, so correcting in kg loses it.
    constexpr auto deficit = world::UnsignedCount{1} << 119u;
    constexpr auto excess = (world::UnsignedCount{1} << 75u) + 1;
    constexpr QuantityCount crossing = deficit + excess;
    constexpr planet::HydrostaticMassCount smaller{std::numeric_limits<world::UnsignedCount>::max() - deficit + 1};
    constexpr planet::HydrostaticMassCount larger{excess, 1};
    std::array<planet::HydrostaticMassCount, planet::referenceRadiiMeters.size()> masses{};
    masses[3] = larger;
    masses[4] = smaller;
    const auto reference = planet::integrateHydrostaticShells(grid, masses, 0).value();
    masses[3] = smaller;
    masses[4] = larger;
    const auto restored = planet::integrateHydrostaticShells(grid, masses, crossing);
    requireSimulationCondition(failures, restored && restored->shells == reference.shells,
                               "Reverse both the carry and borrow before rounding shell densities and enclosed mass");
    masses[4] = {crossing - 1};
    requireSimulationCondition(failures, !planet::integrateHydrostaticShells(grid, masses, crossing),
                               "An extraction exceeding the entire upper shell by one count cannot be reversed");
    masses[4] = larger;
    masses[3].high = std::numeric_limits<std::uint64_t>::max();
    requireSimulationCondition(failures, !planet::integrateHydrostaticShells(grid, masses, crossing),
                               "The carry restoring the lower shell cannot wrap its high word");
}

void checkOpening(int& failures, const world::MaterialInventory& inventory) {
    const auto width = inventory.grid->totalCellCount;
    planet::ThermalHistory history;
    history.appliedSurfaceMassCounts.resize(2 * width);
    history.appliedEnergyCounts.resize(4 * width);
    const auto accepts = [&] {
        const auto clock = time::advanceSimulationClock(history.anchor, 1.);
        return planet::validatedPlanetProfile(inventory, clock, history).has_value();
    };
    auto& applied = history.appliedSurfaceMassCounts;
    for (const auto cell : {0u, width - 1}) {
        const auto amount = inventory.magma.byCell[cell].extracted;
        applied[cell] = -amount.mass;
        applied[width + cell] = amount.mass;
        history.appliedEnergyCounts[2 * width + cell] = -amount.internalEnergy;
        history.appliedEnergyCounts[3 * width + cell] = amount.internalEnergy;
    }
    requireSimulationCondition(failures, accepts(), "The first partial interval opens at exact assembly");
    ++applied[0];
    --applied[width];
    requireSimulationCondition(failures, !accepts(), "No extraction can precede time zero, even by one count");

    history.anchor = planet::nextThermalAnchor({});
    requireSimulationCondition(failures, accepts(), "One earlier count can precede a later partial interval");
    --applied[width];
    requireSimulationCondition(failures, !accepts(), "Reject a one-count leak between anchor and endpoint");
    ++applied[width];
    applied[0] -= 2;
    applied[width] += 2;
    requireSimulationCondition(failures, !accepts(), "The anchor cannot have a net downward extraction");

    applied.assign(2 * width, 0);
    history.appliedEnergyCounts.assign(4 * width, 0);
    requireSimulationCondition(failures, accepts(), "The entire recorded extraction may predate this interval");
    ++applied[0];
    --applied[width];
    requireSimulationCondition(failures, !accepts(), "The opening extraction cannot exceed the endpoint by one count");
}

void checkCorruption(int& failures, const world::MaterialInventory& inventory, const planet::ThermalHistory& history) {
    const auto accepts = [&](const auto& candidate) {
        return planet::validatedPlanetProfile(candidate, history.anchor, history).has_value();
    };
    auto changed = inventory;
    --stock(changed, 2, 0).mass;
    ++stock(changed, 3, 0).mass;
    requireSimulationCondition(failures, !accepts(changed),
                               "An unrecorded count cannot hide in a balanced pair of shells");
    changed = inventory;
    --stock(changed, 2, 0).mass;
    requireSimulationCondition(failures, !accepts(changed), "The upper gain alone cannot certify the lower debit");
    changed = inventory;
    ++changed.magma.byCell.front().extracted.mass;
    requireSimulationCondition(failures, !accepts(changed),
                               "One spurious extraction count must fail before projection");
    changed = inventory;
    auto& accounts = changed.magma.byCell;
    accounts[1].extracted.mass = -1;
    ++accounts.front().extracted.mass;
    requireSimulationCondition(failures, !accepts(changed) && !planet::deriveHydrostaticProfile(changed),
                               "A negative source cannot offset another cell's extraction");
    changed = inventory;
    accounts[1].extracted.mass = std::numeric_limits<QuantityCount>::max();
    requireSimulationCondition(failures, !accepts(changed) && !planet::deriveHydrostaticProfile(changed),
                               "Reject overflow while adding positive extraction counts");
    changed = inventory;
    accounts.pop_back();
    requireSimulationCondition(failures, !accepts(changed) && !planet::deriveHydrostaticProfile(changed),
                               "Cumulative sources must cover every cell");
}

} // namespace

int runMagmaReferenceTests() {
    int failures = 0;
    const auto grid = world::buildWorldGrid(10, planet::referenceRadiiMeters, planet::planetReferenceRadiusMeters);
    auto inventory = planet::makeInitialInventory(grid, 42).value();
    const auto reference = planet::deriveHydrostaticProfile(inventory).value();
    const auto network = planet::buildMantleNetwork(*grid, reference);
    if (!network) {
        requireSimulationCondition(failures, false, "Cannot build the seed 42 mantle network on ten cells per side");
        return failures;
    }
    const auto width = grid->totalCellCount;
    checkWideTransfer(failures, *grid);
    inventory.magma.outlets.emplace_back();
    requireSimulationCondition(failures, !planet::validatedInitialProfile(inventory),
                               "Assembly has no outstanding deliveries");
    inventory.magma.outlets.clear();
    inventory.magma.byCell.resize(width);
    requireSimulationCondition(failures, !planet::validatedInitialProfile(inventory),
                               "Assembly has no extraction accounts before the first transfer");
    inventory.basalDisplacementsMeters.resize(width);
    inventory.surfaceDisplacementsMeters.resize(width);
    extract(inventory, *network, 0, {(world::UnsignedCount{1} << 111u) + 1, world::UnsignedCount{1} << 115u});
    extract(inventory, *network, width - 1, {world::UnsignedCount{1} << 110u, world::UnsignedCount{1} << 114u});
    inventory.magma.outlets.push_back({.direction = grid->cellDirections.front(),
                                       .heightMeters = inventory.surfaceDisplacementsMeters.front(),
                                       .widthMeters = 1.,
                                       .liquid = inventory.magma.byCell.front().delivered});
    const planet::ThermalHistory history{.anchor = planet::nextThermalAnchor({})};
    const auto direct = planet::deriveHydrostaticProfile(inventory);
    const auto restored = planet::validatedPlanetProfile(inventory, history.anchor, history);
    requireSimulationCondition(failures, direct && direct->shells == reference.shells,
                               "Direct integration after two extractions preserves every initial shell exactly");
    requireSimulationCondition(failures, restored && restored->shells == reference.shells,
                               "A closed checkpoint recovers all initial densities, masses and pressures exactly");
    const auto rebuilt = restored ? planet::buildMantleNetwork(*grid, *restored) : nullptr;
    requireSimulationCondition(
        failures,
        rebuilt && rebuilt->referenceBasalMassCounts == network->referenceBasalMassCounts &&
            rebuilt->referenceSurfaceMassCounts == network->referenceSurfaceMassCounts &&
            rebuilt->basalDensityKilogramsPerCubicMeter == network->basalDensityKilogramsPerCubicMeter &&
            rebuilt->densityKilogramsPerCubicMeter == network->densityKilogramsPerCubicMeter,
        "Restored mantle transport retains the exact per-cell assembly masses and reference densities");
    checkOpening(failures, inventory);
    checkCorruption(failures, inventory, history);
    return failures;
}

} // namespace derivean::simulation::test
