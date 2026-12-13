#pragma once
#include "CheckpointOwnershipChecks.hpp"
#include "world-body/fn/Surface.hpp"

namespace derivean::simulation::test::checkpoint {

inline void checkDisplacedTransferAt(int& failures, const Path& path, MaterialInventory inventory, double shift,
                                     double elevation) {
    const auto& grid = *inventory.grid;
    const auto index = locateSurfaceCell(grid, axes[0]);
    inventory.surfaceDisplacementsMeters.resize(grid.totalCellCount);
    inventory.surfaceDisplacementsMeters[index] = shift;
    // The entire cube lies in a single reference interval. The moving wall
    // passes through its centre and separates two distinct stock owners.
    const MetricCube source{{radius + elevation, 0., 0.}, axes, .125};
    const MetricCube destination{{radius + elevation - 1., 0., 0.}, {axes[1], axes[2], axes[0]}, .125};
    const auto exchange = [&](double instant) {
        return std::array{TransferInterval{0., instant, {{source, destination}, {destination, source}}}};
    };
    const auto original = sampleMaterial(inventory, {}, source);
    const auto moved = prepareTransfers(inventory, exchange(1.), parcel::potential);
    requireSimulationCondition(failures,
                               original && original->geometry.parts.size() == 1 && original->shares.size() == 2 &&
                                   moved && moved->history.size() == 4,
                               "A displaced material cut splits the donor and recipient across stock owners");
    if (!moved || !original || original->shares.size() != 2) {
        return;
    }
    saveInventory(path, *moved);
    auto restored = loadInventory(path, inventory.definitions, 1).first;
    const auto rotated = sampleMaterial(restored, {}, destination);
    requireSimulationCondition(failures, rotated && rotated->shares.size() == 2 && rotated->contacts.size() == 1,
                               "A cold read retains the displaced cut in the rotated recipient");
    const auto returned = prepareTransfers(restored, exchange(2.), parcel::potential);
    requireSimulationCondition(failures, returned && returned->history.size() == 8,
                               "The inverse transfer recovers both fragments at the displaced wall");
    if (returned) {
        for (const auto& event : moved->history) {
            const auto back = std::ranges::find(returned->history, event.recipientIdentifier,
                                                &MaterialTransferEvent::sourceIdentifier);
            requireSimulationCondition(failures,
                                       back != returned->history.end() && back->amount == event.amount &&
                                           back->origin == event.origin,
                                       "Each fragment retains its exact counts and origin on the return trip");
        }
    }
    restored.surfaceDisplacementsMeters[index] -= .125;
    requireSimulationCondition(failures, rejected([&] {
                                   saveInventory(path, restored);
                               }),
                               "A receding wall cannot truncate a transferred fragment in a checkpoint");
}

inline void checkDisplacedTransfer(int& failures, const Path& path) {
    checkDisplacedTransferAt(failures, path, parcel::stocks(), .25, .25);
    // At either sign, the cut originally 500 m below the surface moves by
    // 1600 - 500/2 m, beyond the two nearest reference cuts on that side.
    auto inventory = stock();
    inventory.grid = buildWorldGrid(3,
                                    std::array{radius / 2., radius - 3000., radius - 1500., radius - 500., radius,
                                               radius + 500., radius + 1500., radius + 30000.},
                                    radius);
    for (double depth : {250., 750.}) {
        const auto root = sampleVolume(*inventory.grid, {}, axes[0], depth).value().address;
        const double mass = volumeCubicMeters(*inventory.grid, root) * 2000.;
        requireSimulationCondition(failures,
                                   assignMaterial(inventory, root, std::array{portion(root, mass, 3. * mass)}),
                                   "Allocate two distinct owners next to a moving internal wall");
    }
    checkDisplacedTransferAt(failures, path, inventory, 1600., 850.);
    checkDisplacedTransferAt(failures, path, inventory, -1600., -1850.);
}

} // namespace derivean::simulation::test::checkpoint
