#pragma once

#include "ParcelFixture.hpp"
#include "world-archive/fn/Encoding.hpp"
#include "world-archive/fn/InventoryCheckpoint.hpp"
#include "world-archive/service/CheckpointFile.hpp"
#include "world-body/fn/Ownership.hpp"

namespace derivean::simulation::test::checkpoint {
using namespace spatial;
using Path = std::filesystem::path;

inline bool rejected(auto operation) {
    try {
        operation();
    } catch (const std::runtime_error&) {
        return true;
    }
    return false;
}

inline void checkCarriedIdentity(int& failures, const Path& path, const MaterialInventory& carried) {
    auto changed = carried;
    auto& parts = changed.movingParts.at(parcel::holder).portions;
    const auto original = parts.front();
    parts.front().identity = parts.back().identity;
    requireSimulationCondition(
        failures,
        original.identity != parts.front().identity &&
            original.portion.composition == parts.back().portion.composition && rejected([&] {
                saveInventory(path, changed);
            }),
        "Reassigning held stock to another known material with the same elements contradicts history");
    parts.front() = original;
    const auto& first = carried.history.front();
    parts.front().portion.identifier = first.sourceIdentifier;
    requireSimulationCondition(failures, rejected([&] {
                                   saveInventory(path, changed);
                               }),
                               "One portion cannot be counted under both a moving and a stationary owner");
    parts.front() = original;
    ++parts.front().identity.version;
    requireSimulationCondition(
        failures,
        rejected([&] {
            saveInventory(path, changed);
        }) &&
            !prepareTransfers(changed, std::array{TransferInterval{0., 2., {parcel::attach}}}, parcel::potential),
        "An unknown moving definition cannot be saved or put down");
    const auto recovered = loadInventory(path, carried.definitions, 1).first;
    double support = 0.;
    for (const auto& event : recovered.history) {
        support += portionSupportCubicMeters(recovered, event.route.recipient);
        requireSimulationCondition(failures,
                                   identityAt(recovered, event.route.recipient) == event.recipientMaterial &&
                                       event.recipientMaterial == event.material &&
                                       event.recipientComposition == event.composition,
                                   "The original moving owner survives every rejected replacement");
    }
    requireSimulationNear(failures, "Two held fragments support one 12.5 cm cube", support, 1. / 512., 1.e-14, "m^3");
}

inline void checkAccountingVersion(int& failures, const Path& path) {
    auto inventory = stock();
    saveInventory(path, inventory);
    // Keep a complete, checksummed archive with exactly the same count widths.
    // The energy interpretation alone makes this checkpoint incompatible.
    archive::PendingFile stale(path);
    {
        archive::CheckpointFile current(path);
        std::uint64_t position{};
        auto bytes = current.read(position);
        archive::Decoder reader{bytes};
        std::string signature;
        std::array<std::uint32_t, 7> format{};
        reader(signature, format);
        format[1] = 1;
        archive::Encoder header;
        header(signature, format);
        std::ranges::copy(header.bytes, bytes.begin());
        stale.append(bytes);
        while (!current.atEnd(position)) {
            stale.append(current.read(position));
        }
    }
    static_cast<void>(stale.seal());
    stale.publish();
    requireSimulationCondition(failures, rejected([&] {
                                   static_cast<void>(loadInventory(path, inventory.definitions, 1));
                               }),
                               "Reject an archive with a different energy reference before loading stock");
}
} // namespace derivean::simulation::test::checkpoint
