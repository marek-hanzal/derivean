#pragma once
#include "SimulationTestSupport.hpp"
#include "insert-motion/fn/AdvanceInserts.hpp"
#include "world-archive/fn/Encoding.hpp"
#include "world-archive/fn/InventoryCheckpoint.hpp"
#include "world-transfer/fn/PrepareTransfers.hpp"
#include <chrono>

namespace derivean::simulation::test::pulses {
inline void checkCheckpoint(int& failures, world::MaterialInventory inventory, const magma::MagmaOcean& ocean,
                            world::MetricCube source) {
    if (!magma::advanceInserts(inventory, ocean, 1.e-5)) {
        requireSimulationCondition(failures, false, "Create a moving pulse for checkpointing");
        return;
    }
    source.centerMeters.coordinateX -= .125;
    auto destination = source;
    destination.centerMeters.coordinateX -= .5;
    world::TransferInterval interval{0., 2., {{source, destination}, {destination, source}}};
    auto second = world::prepareTransfers(inventory, std::array{interval}, [](auto, auto) {
        return 0.;
    });
    if (!second || !magma::advanceInserts(*second, ocean, 1.e-8)) {
        requireSimulationCondition(failures, false, "Advance the moved wave to the checkpoint");
        return;
    }
    auto directory = std::filesystem::current_path();
    if (directory.filename() == "@simulation") {
        directory = directory.parent_path();
    }
    directory /= ".out";
    std::filesystem::create_directories(directory);
    const auto path =
        directory / ("pulse-" + std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
    world::saveInventory(path, *second);
    auto restored = world::loadInventory(path, second->definitions, 1).first;
    const auto encoded = [](const world::MaterialInventory& state) {
        world::archive::Encoder encoder;
        encoder(state.layouts, state.history);
        return encoder.bytes;
    };
    requireSimulationCondition(failures, encoded(restored) == encoded(*second),
                               "Checkpoint keeps the pulse geometry, integer momentum, kinetic energy and receipts");
    requireSimulationCondition(failures,
                               magma::advanceInserts(restored, ocean, 1.e-7) &&
                                   magma::advanceInserts(*second, ocean, 1.e-7) &&
                                   encoded(restored) == encoded(*second),
                               "Reloaded and uninterrupted characteristics propagate identically");
    std::filesystem::remove(path);
}
} // namespace derivean::simulation::test::pulses
