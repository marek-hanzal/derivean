#include "SimulationTestSupport.hpp"
#include "planet-checkpoint/fn/RecoverFlow.hpp"
#include "planet/constant/PlanetConstants.hpp"
#include "world-grid/fn/WorldGrid.hpp"

#include <array>
#include <limits>
#include <memory>
#include <stdexcept>
#include <vector>

namespace derivean::simulation::test {
namespace {

void checkShells(int& failures) {
    auto inventory = std::make_shared<world::MaterialInventory>();
    inventory->grid = world::buildWorldGrid(3, planet::referenceRadiiMeters, planet::planetReferenceRadiusMeters);
    const auto width = inventory->grid->totalCellCount;
    constexpr world::QuantityCount stock = world::UnsignedCount{1} << 120u;
    constexpr world::QuantityCount extraction = (world::UnsignedCount{1} << 75u) + 1;
    auto network = std::make_shared<planet::MantleNetwork>();
    network->referenceBasalMassCounts.assign(width, stock);
    network->referenceSurfaceMassCounts.assign(width, stock);
    network->basalDensityKilogramsPerCubicMeter = 3500.;
    network->densityKilogramsPerCubicMeter = 3000.;
    network->gravityMetersPerSecondSquared = network->basalGravityMetersPerSecondSquared = 10.;
    planet::PlanetMaterials materials{.inventory = inventory, .network = network};
    std::vector<world::QuantityCount> before(2 * width, stock);
    auto after = before;
    world::MagmaInventory opening;
    const auto accepts = [&](bool closed) {
        planet::SilicateColumnState columns;
        columns.massCounts = closed ? after : before;
        columns.massKilograms.resize(columns.massCounts.size());
        auto expected = columns.massCounts;
        auto recorded = before;
        if (!closed) {
            for (std::size_t index = 0; index < before.size(); ++index) {
                recorded[index] = after[index] - before[index];
            }
        }
        return planet::recoverSurfaceMasses(materials, columns, expected, recorded, opening, closed, false) &&
               columns.massCounts == before && expected == after;
    };

    for (const bool closed : {false, true}) {
        opening = {};
        before.assign(2 * width, stock);
        after = before;
        inventory->magma.byCell.resize(width);
        inventory->magma.byCell.front().extracted = {extraction, extraction};
        after.front() -= extraction;
        after[width] += extraction;
        requireSimulationCondition(failures, accepts(closed), "A radial transfer matches the cumulative extraction");
        before = after;
        inventory->magma = {};
        requireSimulationCondition(failures, !accepts(closed),
                                   "A balanced unrecorded transfer at both endpoints must not survive replay");

        opening.byCell.resize(width);
        opening.byCell.front().extracted = {extraction, extraction};
        inventory->magma = opening;
        inventory->magma.byCell.back() = {{2 * extraction, 2 * extraction}, {extraction, extraction}};
        // Lateral exchange changes which cells hold the mass, not the radial totals.
        after[1] -= 2 * extraction;
        after.back() += 2 * extraction;
        requireSimulationCondition(failures, accepts(closed),
                                   "Both shells count gross extraction once, including melt retained in rock");
        // A wrapping sum of these three spurious sources would leave the
        // earlier extraction unchanged, as would the cancelling signed pair.
        opening.byCell[1].extracted.mass = std::numeric_limits<world::QuantityCount>::max();
        opening.byCell[2].extracted.mass = std::numeric_limits<world::QuantityCount>::max();
        opening.byCell[3].extracted.mass = 2;
        requireSimulationCondition(failures, !accepts(closed), "Reject a wrapped extraction sum at the opening");
        opening.byCell[1].extracted.mass = -1;
        opening.byCell[2].extracted.mass = 1;
        opening.byCell[3].extracted.mass = 0;
        requireSimulationCondition(failures, !accepts(closed), "A negative extraction cannot hide in another cell");
        opening.byCell[1] = opening.byCell[2] = {};
        --before[1];
        ++before[width];
        requireSimulationCondition(failures, !accepts(closed),
                                   "A one-count transfer at the opening cannot borrow from a valid closing budget");
        ++before[1];
        --before[width];
        --after[1];
        ++after[width];
        requireSimulationCondition(failures, !accepts(closed),
                                   "A one-count transfer at the close needs its own extraction");
        ++after[1];
        requireSimulationCondition(failures, !accepts(closed), "An extra surface count cannot escape a basal check");
        --after[width];
        ++after[1];
        requireSimulationCondition(failures, !accepts(closed), "A missing debit cannot escape a surface check");
        inventory->magma = {};
    }
}

void checkOpeningOutlets(int& failures) {
    const auto grid = world::buildWorldGrid(3, planet::referenceRadiiMeters, planet::planetReferenceRadiusMeters);
    auto inventory =
        world::makeInventory(grid, {{{"silicate", 1}, "silicate mixture"}}, {{{{"silicate", 1.}}}}, {"start"}).value();
    const auto address = world::columnAddress(*grid, grid->transitionIntervals + 3, 0);
    constexpr world::QuantityCount amount = (world::UnsignedCount{1} << 76u) + 1;
    const world::MaterialContribution host{{"silicate", 1}, {{4 * amount, 8 * amount, {}}, 0, 0, address}};
    if (!world::assignMaterial(inventory, address, std::array{host})) {
        throw std::runtime_error("Cannot assemble magma replay fixture");
    }
    const auto width = grid->totalCellCount;
    planet::SilicateColumnState columns;
    columns.heightMeters.resize(width);
    columns.basalDisplacementsMeters.resize(width);
    columns.massCounts.resize(width, 2 * amount);
    columns.energyCounts.resize(width, 4 * amount);
    world::MagmaInventory opening;
    opening.byCell.resize(width);
    opening.byCell.front() = {{3 * amount, 6 * amount}, {2 * amount, 4 * amount}};
    for (const auto marker : {0u, 1u}) {
        opening.outlets.push_back({0, marker, grid->cellDirections.front(), 0., 1., {amount, 2 * amount}});
    }
    const auto accepts = [&] {
        return planet::validOpeningMagma(inventory, columns, opening);
    };
    requireSimulationCondition(failures, accepts(), "Two liquid portions can fill the opening host exactly");
    --columns.massCounts.front();
    requireSimulationCondition(failures, !accepts(),
                               "Reject both outlets together exceeding opening mass by one count");
    ++columns.massCounts.front();
    --columns.energyCounts.front();
    requireSimulationCondition(failures, !accepts(), "Reject the same overdraft of opening thermal energy");
    ++columns.energyCounts.front();
    opening.outlets.front().cellIndex = width;
    requireSimulationCondition(failures, !accepts(), "Invalid outlet addresses must fail before reading a host plane");
    opening.outlets.front().cellIndex = 0;
    opening.byCell.pop_back();
    requireSimulationCondition(failures, !accepts(), "Reject a missing cell even when that cell has no outlets");
    requireSimulationCondition(failures,
                               world::materialAt(inventory, address).portions.front().balance == host.portion.balance &&
                                   inventory.magma == world::MagmaInventory{},
                               "Opening validation leaves the current stock intact");
}

} // namespace

int runMagmaReplayTests() {
    int failures{};
    checkShells(failures);
    checkOpeningOutlets(failures);
    return failures;
}

} // namespace derivean::simulation::test
