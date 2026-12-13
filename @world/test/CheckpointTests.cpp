#include "CheckpointOwnershipChecks.hpp"
#include "DisplacedTransferChecks.hpp"
#include "StratumChecks.hpp"
#include "SurfaceDisplacementChecks.hpp"
#include "world-archive/fn/InventoryCheckpoint.hpp"
#include "world-archive/service/CheckpointFile.hpp"
#include "world-balance/fn/Posting.hpp"
#include "world-body/fn/Ownership.hpp"
#include "world-body/fn/Placement.hpp"
#include "world-transfer/fn/PrepareTransfers.hpp"
#include <chrono>
#include <fstream>

namespace derivean::simulation::test {
namespace {
using namespace spatial;
using namespace checkpoint;
constexpr VolumeAddress upper{centerBlock, {1, 1, 2}};
constexpr TransferRoute route{{middle, 0}, {upper, 0}};

void checkTunnel(int& failures, const Path& path) {
    auto inventory = stock();
    const auto solid = portion(middle, 12., 3.);
    MaterialLayout layout{{}, axes, {{0}}, {}};
    for (int depth = 0; depth < 8; ++depth) {
        layout.patches.push_back({{-.0625, -.0625, (depth - 3.5) / 8.}, .125, {}});
    }
    requireSimulationCondition(failures,
                               assignMaterial(inventory, middle, std::array{solid}) &&
                                   assignLayout(inventory, middle, layout) &&
                                   splitVolume(*inventory.grid, inventory.partition, middle, Division::Horizontal) &&
                                   assignMaterial(inventory, upper, std::array{portion(upper, 3., 1., true)}),
                               "Tunnel between two block reads");
    saveInventory(path, inventory);
    auto catalog = inventory.definitions;
    std::ranges::reverse(catalog);
    catalog.push_back({{"additional", 2}, "solid"});
    auto restored = loadInventory(path, catalog, 1).first;
    const auto pinned = materialAt(restored, middle);
    const auto steam = materialAt(restored, upper);
    evictStoredBlocks(restored);
    requireSimulationCondition(
        failures,
        blockResidency(restored).cached == 0 && definitionAt(pinned, 0).identity == solid.identity &&
            definitionAt(steam, 0).identity.name == "steam" && pinned.portions[0].balance == solid.portion.balance &&
            restored.partition == inventory.partition,
        "An evicted plane remains valid for readers and stable identities survive reorder");
    const auto sample = sampleMaterial(restored, restored.partition, {{}, axes, 1.});
    requireSimulationCondition(
        failures,
        sample && sample->shares.size() == 2 &&
            hasPassage(*sample, sample->shares.front().region.state == MaterialState::Empty ? 0 : 1, 4, 5) &&
            areaOf(*sample) == .5 && blockResidency(restored).cached == 1,
        "Reconstruct the passage and its exact internal contact after dropping every plane");
    catalog.erase(catalog.begin());
    requireSimulationCondition(failures, rejected([&] {
                                   static_cast<void>(loadInventory(path, catalog, 1));
                               }),
                               "Missing steam definition must not produce empty space");
    auto changed = inventory.definitions;
    ++changed.front().identity.version;
    requireSimulationCondition(failures, rejected([&] {
                                   static_cast<void>(loadInventory(path, changed, 1));
                               }),
                               "Reject a different recipe version");
}

void checkContinuation(int& failures, const Path& path) {
    auto inventory = stock();
    auto donor = portion(middle);
    const QuantityCount large = static_cast<QuantityCount>(UnsignedCount{1} << 115U);
    donor.portion.balance = {large, -large + 5, {large + 3, -large - 1, 2}};
    requireSimulationCondition(failures,
                               assignMaterial(inventory, middle, std::array{donor}) &&
                                   assignMaterial(inventory, upper, std::array{portion(upper)}) &&
                                   postBalance(inventory, route, {0, 1}, 2) == MaterialBalance{},
                               "Store exact counts and directed rounding tails");
    FaceProposal face{route, middle, upper, 5, {0, 3, {-1, 1, 0}}, 2};
    face.channel = FaceChannel::Contact;
    TransferInterval step{1.e17, .125, {}, {face}};
    const auto advance = [&](const MaterialInventory& state) {
        return prepareTransfers(state, std::span(&step, 1), [](auto, auto) {
            return 0.;
        });
    };
    const auto opening = advance(inventory).value();
    auto refined = opening;
    requireSimulationCondition(failures, splitVolume(*refined.grid, refined.partition, middle, Division::Horizontal),
                               "Refine the donor while exact fractions are pending");
    auto archived = saveInventory(path, refined, {}, 1);
    auto restored = loadInventory(path, inventory.definitions, 1).first;
    requireSimulationCondition(
        failures,
        coarsenAtLeaf(*restored.grid, restored.partition, childVolume(middle, Division::Horizontal, 1)) &&
            restored.partition == opening.partition,
        "Merge the restored donor before resuming the face");
    requireSimulationCondition(failures,
                               restored.lastTransferInstant == opening.lastTransferInstant && !advance(restored) &&
                                   restored.faceContinuation == opening.faceContinuation &&
                                   restored.remainders == opening.remainders && !restored.remainders.empty() &&
                                   !restored.faceContinuation.remainders.empty(),
                               "Resume a fractional interval without repeating its heat");
    step.localSeconds = .25;
    evictStoredBlocks(restored);
    const auto expected = advance(opening).value();
    auto next = advance(restored).value();
    requireSimulationCondition(
        failures,
        portionAt(next, route.source).balance == portionAt(expected, route.source).balance &&
            portionAt(next, route.recipient).balance == portionAt(expected, route.recipient).balance &&
            next.faceContinuation == expected.faceContinuation && next.history.size() == 1 &&
            next.history.front().amount == expected.history.front().amount && blockResidency(next).modified == 2,
        "A cold transfer debits and credits exactly the same 128-bit units");
    saveInventory(path, next);
    evictStoredBlocks(*archived);
    requireSimulationCondition(
        failures,
        portionAt(*archived, route.source).balance == donor.portion.balance &&
            portionAt(loadInventory(path, inventory.definitions, 1).first, route.source).balance ==
                portionAt(next, route.source).balance,
        "Replacing the path does not change the generation of existing readers");
}

void checkCarriedParcel(int& failures, const Path& path) {
    using namespace parcel;
    auto inventory = stocks();
    const auto original = sampleMaterial(inventory, {}, source).value();
    TransferInterval pickup{0., 1., {lift}};
    pickup.partition = VolumePartition{{middle, Division::Horizontal}};
    const auto carried = prepareTransfers(inventory, std::array{pickup}, potential).value();
    saveInventory(path, carried);
    checkCarriedIdentity(failures, path, carried);
    auto restored = loadInventory(path, inventory.definitions, 1).first;
    evictStoredBlocks(restored);
    const auto gap = [&](const auto& state) {
        const auto sample = sampleMaterial(state, state.partition, source);
        return sample && sample->shares.size() == 1 && sample->shares.front().region.state == MaterialState::Empty &&
               sample->shares.front().massKilograms == 0. && sample->shares.front().region.owners.empty();
    };
    requireSimulationCondition(
        failures,
        gap(restored) && restored.movingParts.size() == 1 &&
            coarsenAtLeaf(*restored.grid, restored.partition, childVolume(middle, Division::Horizontal, 2)),
        "The holder keeps the cut across restart while the original site stays empty");
    for (const auto& event : carried.history) {
        const auto stock = portionAt(restored, event.route.recipient);
        requireSimulationCondition(failures,
                                   stock.identifier == event.recipientIdentifier && stock.balance == event.amount &&
                                       stock.composition == event.composition && stock.origin == event.origin,
                                   "Only the moving owner holds the exact withdrawn quantities");
    }
    const MaterialMove release{destination, destination, holder};
    const auto placed = prepareTransfers(restored, std::array{TransferInterval{0., 2., {release}}}, potential);
    requireSimulationCondition(failures, placed.has_value(), "Explicit attachment at the empty destination");
    if (!placed) {
        return;
    }
    saveInventory(path, *placed);
    const auto finalState = loadInventory(path, inventory.definitions, 1).first;
    const auto deposited = sampleMaterial(finalState, finalState.partition, destination).value();
    evictStoredBlocks(finalState);
    requireSimulationCondition(
        failures,
        gap(finalState) && finalState.history.size() == 4 && finalState.partition.empty() &&
            finalState.movingParts.empty() && finalState.partIndex.empty() && deposited.shares.size() == 2 &&
            deposited.contacts.size() == 1,
        "The final owner survives eviction without refilling the source or retaining a second copy");
    requireSimulationNear(failures, "Deposited interface", areaOf(deposited), areaOf(original), 1.e-11, "m²");
    const auto view = materialAt(finalState, middle);
    for (const auto& event : carried.history) {
        const auto found = std::ranges::find(view.portions, event.recipientIdentifier, &MaterialPortion::identifier);
        requireSimulationCondition(failures,
                                   found != view.portions.end() && found->balance == event.amount &&
                                       found->origin == event.origin && found->composition == event.composition,
                                   "Attachment retains the exact stock and provenance of each carried fragment");
    }
}

void checkPublication(int& failures, const Path& path) {
    auto inventory = stock();
    MovingPart part{{portion(middle, 6., 30., true)}, {{}, axes, {}, {{{}, 1., {{0}}}}}, {.75, {.25, -.5, .125}}, {}};
    constexpr PartIdentity identity{8, 2};
    requireSimulationCondition(failures, assignMaterial(inventory, middle, {}) && assignPart(inventory, identity, part),
                               "A rotated portion with a moving owner");
    saveInventory(path, inventory);
    {
        archive::PendingFile interrupted(path);
        interrupted.append(std::array{std::byte{1}});
    }
    {
        const auto restored = loadInventory(path, inventory.definitions, 1).first;
        requireSimulationCondition(
            failures,
            restored.partIndex == inventory.partIndex &&
                materialAtPoint(restored, {}).owners == std::vector{PortionAddress{identity, 0}} &&
                restored.movingParts.at(identity).orientation.scalar ==
                    inventory.movingParts.at(identity).orientation.scalar,
            "An interrupted write preserves the previous owner's orientation and spatial references");
    }
    std::filesystem::resize_file(path, std::filesystem::file_size(path) - 1);
    requireSimulationCondition(failures, rejected([&] {
                                   static_cast<void>(loadInventory(path, inventory.definitions, 1));
                               }),
                               "Never accept an incomplete checkpoint footer");
    saveInventory(path, inventory);
    std::fstream damage(path, std::ios::in | std::ios::out | std::ios::binary);
    damage.seekp(-1, std::ios::end);
    damage.put('X');
    damage.close();
    requireSimulationCondition(failures, rejected([&] {
                                   static_cast<void>(loadInventory(path, inventory.definitions, 1));
                               }),
                               "Corrupted checkpoint bytes are rejected");
}
} // namespace

int runCheckpointTests() {
    int failures = 0;
    auto directory = std::filesystem::current_path();
    if (directory.filename() == "@simulation") {
        directory = directory.parent_path();
    }
    directory /= ".out";
    std::filesystem::create_directories(directory);
    const auto path =
        directory / ("checkpoint-" + std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
    checkAccountingVersion(failures, path);
    checkDisplacedTransfer(failures, path);
    checkSurface(failures, path);
    strata::checkColdFront(failures, path);
    checkTunnel(failures, path);
    checkContinuation(failures, path);
    checkCarriedParcel(failures, path);
    checkPublication(failures, path);
    std::filesystem::remove(path);
    return failures;
}
} // namespace derivean::simulation::test
