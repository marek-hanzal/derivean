#pragma once

#include "SimulationTestSupport.hpp"
#include "planet/schema/PlanetAssembly.hpp"
#include "world-balance/fn/Posting.hpp"
#include "world-balance/fn/Quantities.hpp"
#include "world-material/fn/Inventory.hpp"
#include "world-volume/fn/Volume.hpp"

#include <algorithm>
#include <numeric>

namespace derivean::simulation::test {

// Homogeneous samples only. No assumption about which game voxels intersect the volume.
inline void checkMaterialTransfer(int& failures, const planet::PlanetAssembly& assembly,
                                  const chemistry::ElementMasses& retained, std::uint32_t surfaceCell,
                                  std::uint32_t radialIndex) {
    using namespace world;
    const auto& grid = *assembly.grid;
    const auto source = columnAddress(grid, radialIndex, surfaceCell);
    const auto recipient = columnAddress(grid, radialIndex, (surfaceCell + 1) % grid.totalCellCount);
    const TransferRoute route{{source, 0}, {recipient, 0}};
    auto inventory = *assembly.materials->inventory;
    writableBlock(inventory, source);
    writableBlock(inventory, recipient);
    const auto& donor = materialAt(inventory, source).portions.front();
    const auto& receiver = materialAt(inventory, recipient).portions.front();
    const auto recipe = donor.composition;
    const auto initialSource = donor.balance;
    const auto initialRecipient = receiver.balance;
    const auto& fractions = inventory.compositions.at(donor.composition).massFractions;
    const auto nitrogen = std::ranges::find_if(fractions, [](const auto& entry) {
        return entry.first == "nitrogen";
    });
    const auto volume = volumeCubicMeters(grid, source);
    const double density = massKilograms(initialSource) / volume;
    const double heatDensity = internalEnergyJoules(initialSource) / volume;
    constexpr int voxelCount = 8 * 8 * 8;
    const auto bulk = makeBalance(density, heatDensity);
    if (!bulk || nitrogen == fractions.end() || !(nitrogen->second > 0.) ||
        postBalance(inventory, route, *bulk) != bulk) {
        requireSimulationCondition(failures, false, "Post one cubic metre with its nitrogen and internalEnergy");
        return;
    }
    const auto bulkSource = donor.balance;
    const auto bulkRecipient = receiver.balance;
    requireSimulationCondition(failures,
                               initialSource.mass - bulkSource.mass == bulk->mass &&
                                   bulkRecipient.mass - initialRecipient.mass == bulk->mass &&
                                   initialSource.internalEnergy - bulkSource.internalEnergy == bulk->internalEnergy &&
                                   bulkRecipient.internalEnergy - initialRecipient.internalEnergy ==
                                       bulk->internalEnergy,
                               "Measure both sides of the bulk posting in integer units");
    if (postBalance(inventory, {route.recipient, route.source}, *bulk) != bulk || donor.balance != initialSource ||
        receiver.balance != initialRecipient) {
        requireSimulationCondition(failures, false, "Reverse bulk posting restores both portions");
        return;
    }
    for (int index = 0; index < voxelCount; ++index) {
        // A bulk balance need not be divisible by 512. Difference consecutive
        // integer prefixes to post every quantum exactly once.
        const auto share = [&](QuantityCount total) {
            return total * (index + 1) / voxelCount - total * index / voxelCount;
        };
        const MaterialBalance voxel{share(bulk->mass), share(bulk->internalEnergy)};
        const auto before = donor.balance;
        const auto other = receiver.balance;
        if (postBalance(inventory, route, voxel) != voxel || before.mass - donor.balance.mass != voxel.mass ||
            receiver.balance.mass - other.mass != voxel.mass ||
            before.internalEnergy - donor.balance.internalEnergy != voxel.internalEnergy ||
            receiver.balance.internalEnergy - other.internalEnergy != voxel.internalEnergy) {
            requireSimulationCondition(failures, false, "Both stocks change by one voxel at every posting");
            return;
        }
    }
    requireSimulationCondition(
        failures,
        inventory.remainders.empty() && donor.balance == bulkSource && receiver.balance == bulkRecipient &&
            donor.composition == recipe && receiver.composition == recipe &&
            materialAt(*assembly.materials->inventory, source).portions.front().balance == initialSource &&
            materialAt(*assembly.materials->inventory, recipient).portions.front().balance == initialRecipient,
        "512 voxels reproduce both exact bulk balances with the same composition");
    // Check the inventory recipe against the chemical budget from before spatial assignment.
    const double fraction = retained[chemistry::nitrogen] / std::accumulate(retained.begin(), retained.end(), 0.);
    const double expected = density * fraction;
    const double lost = massKilograms({initialSource.mass - donor.balance.mass}) * nitrogen->second;
    const double gained = massKilograms({receiver.balance.mass - initialRecipient.mass}) * nitrogen->second;
    requireSimulationCondition(failures, lost == expected && gained == expected && expected > 0.,
                               "Trace nitrogen follows the exact mass difference on each side");
    if (currentTest.verbose) {
        std::printf("cells=%u column=%u radial=%u mass=%.17g kg energy=%.17g J nitrogen=%.17g kg per voxel\n",
                    grid.totalCellCount, surfaceCell, radialIndex, massKilograms(*bulk) / voxelCount,
                    internalEnergyJoules(*bulk) / voxelCount, expected / voxelCount);
    }
}

} // namespace derivean::simulation::test
