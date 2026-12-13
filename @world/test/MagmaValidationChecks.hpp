#pragma once

#include "SimulationTestSupport.hpp"
#include "world-magma/fn/ValidateMagma.hpp"
#include "world-material/fn/Inventory.hpp"
#include "world-volume/fn/Volume.hpp"

#include <limits>
#include <utility>

namespace derivean::simulation::test::checkpoint {
using namespace world;

inline void checkMagmaAccounts(int& failures, const MaterialInventory& inventory) {
    const auto& grid = *inventory.grid;
    const auto& magma = inventory.magma;
    const auto& extracted = magma.byCell[5].extracted;
    requireSimulationCondition(failures, validMagma(grid, {}) && validMagma(inventory),
                               "Empty before extraction, then multiple deliveries can exactly fill one host");
    MagmaInventory stopped;
    stopped.byCell.resize(grid.totalCellCount);
    requireSimulationCondition(failures, !validMagma(grid, stopped), "A dense archive needs at least one extraction");
    stopped.byCell[3].extracted = {1, 2};
    requireSimulationCondition(failures, validMagma(grid, stopped), "An intrusion needs no surface delivery");
    stopped.byCell[3].delivered = {1, 1};
    stopped.lava.push_back({.markerIndex = 3, .pulses = 1, .delivered = {1, 1}, .floorMass = 1});
    requireSimulationCondition(failures, validMagma(grid, stopped), "A cooled delivery remains in the gross budget");
    auto repeated = magma;
    const auto count = grid.totalCellCount + 1;
    repeated.outlets.assign(count, magma.outlets.back());
    repeated.byCell[1].delivered = {3 * count, 5 * count};
    repeated.assimilated = {};
    repeated.byCell[5].delivered = repeated.lava.front().delivered;
    requireSimulationCondition(failures, validMagma(grid, repeated),
                               "Several intervals can leave more active batches than there are markers");
    auto changed = magma;
    const auto reject = [&](const char* description) {
        requireSimulationCondition(failures, !validMagma(grid, changed), description);
        changed = magma;
    };
    changed.byCell.clear();
    reject("Reject a batch without accounts");
    changed.byCell.pop_back();
    reject("Reject a truncated source grid");
    changed.byCell[2].extracted = {-1, -1};
    reject("Reject a negative extraction even away from any active outlet");
    changed.byCell[2].extracted = {0, 1};
    reject("Reject extraction energy without mass");
    changed.byCell[5].delivered = {1, 0};
    changed.outlets.erase(changed.outlets.begin() + 1);
    reject("Reject a historical delivery with mass but no energy");
    changed.byCell[5].delivered.mass = extracted.mass + 1;
    reject("Gross delivered mass cannot exceed the local extraction");
    changed.byCell[5].delivered.internalEnergy = extracted.internalEnergy + 1;
    reject("Gross delivered energy cannot exceed the local extraction");
    --changed.byCell[1].delivered.mass;
    reject("Two nonadjacent batches together exceed gross delivered mass by one count");
    --changed.byCell[1].delivered.internalEnergy;
    reject("Two nonadjacent batches together exceed gross delivered energy by one count");
    constexpr auto maximum = std::numeric_limits<QuantityCount>::max();
    MagmaInventory full;
    full.byCell.resize(grid.totalCellCount);
    full.byCell[1] = {{maximum, maximum}, {maximum, maximum}};
    full.outlets = {magma.outlets.front(), magma.outlets.back()};
    changed = full;
    changed.outlets.front().liquid.mass = maximum;
    reject("Reject overflow while adding mass for the same cell");
    changed = std::move(full);
    changed.outlets.front().liquid.internalEnergy = maximum;
    reject("Reject overflow while adding energy for the same cell");
    changed.outlets.back().cellIndex = grid.totalCellCount;
    reject("Reject an unaddressable source cell");
    changed.outlets.back().markerIndex = grid.totalCellCount;
    reject("Reject a marker outside the original grid");
    changed.outlets.back().direction = grid.cellDirections[5];
    reject("A unit ray in another column cannot spend this column's delivery");
    auto& direction = changed.outlets.back().direction;
    direction = {2. * direction.coordinateX, 2. * direction.coordinateY, 2. * direction.coordinateZ};
    reject("Reject a ray in the right cell that has twice the unit length");
    changed.outlets.back().direction = {};
    reject("Reject a missing ray");
    changed.outlets.back().heightMeters = std::numeric_limits<double>::quiet_NaN();
    reject("Reject a nonfinite height");
    changed.outlets.back().heightMeters = grid.outerRadiusMeters - grid.planetRadiusMeters + 1.;
    reject("An older delivery still needs a location within the grid");
    changed.outlets.back().widthMeters = std::numeric_limits<double>::infinity();
    reject("Reject an infinite opening");
    changed.outlets.back().widthMeters = 0.;
    reject("Reject a closed opening at arrival");
    changed.outlets.back().liquid.mass = 0;
    reject("Every batch needs positive mass");
    changed.outlets.back().liquid.internalEnergy = 0;
    reject("Every batch needs positive internal energy");
}

inline void checkMagmaStocks(int& failures, const MaterialInventory& inventory) {
    auto changed = inventory;
    const auto& grid = *inventory.grid;
    const auto host = columnAddress(grid, grid.transitionIntervals + 3, 1);
    auto& block = writableBlock(changed, host);
    auto& balance = block.portions.front().balance;
    --balance.mass;
    requireSimulationCondition(failures, validMagma(grid, changed.magma) && !validMagma(changed),
                               "Gross accounts fit but the upper stock is one mass count short");
    ++balance.mass;
    --balance.internalEnergy;
    requireSimulationCondition(failures, !validMagma(changed), "The upper stock is one energy count short");
    block.ranges.clear();
    requireSimulationCondition(failures, !validMagma(changed), "A malformed plane cannot back a batch");
    changed.blocks = {};
    requireSimulationCondition(failures, !validMagma(changed), "A missing host cannot back a batch");
}

} // namespace derivean::simulation::test::checkpoint
