#include "SpatialFixture.hpp"
#include "world-body/fn/Ownership.hpp"
#include "world-body/fn/Placement.hpp"
#include "world-transfer/fn/PrepareTransfers.hpp"
#include <stdexcept>

namespace derivean::simulation::test {
namespace {
using namespace spatial;

constexpr PartIdentity holder{13, 2};
constexpr MetricCube source{{radius, 0., 0.}, axes, .125};
constexpr MetricCube destination{{0., 0., 0.}, {axes[1], axes[2], axes[0]}, .125};
constexpr MaterialMove lift{source, destination, {}, holder};
constexpr MaterialMove attach{destination, source, holder};
constexpr auto potential = [](Vector3Double from, Vector3Double to) {
    return 3. * (to.coordinateY - from.coordinateY);
};

MaterialInventory stocks() {
    auto inventory = stock();
    const auto geometry = intersectCube(*inventory.grid, {}, source).value();
    if (geometry.parts.size() != 2 || !assignMaterial(inventory, middle, {})) {
        throw std::runtime_error("Missing parcel geometry");
    }
    for (const auto& part : geometry.parts) {
        const auto mass = volumeCubicMeters(*inventory.grid, part.address) * 2000.;
        auto entry = portion(part.address, mass, 3. * mass, part.address == geometry.parts.front().address);
        if (!assignMaterial(inventory, part.address, std::array{entry})) {
            throw std::runtime_error("Missing source");
        }
    }
    return inventory;
}

void checkRoundTrip(int& failures) {
    const auto original = stocks();
    const auto initial = sampleMaterial(original, {}, source).value();
    const auto candidate = prepareTransfers(original, std::array{TransferInterval{0., 1., {lift}}}, potential);
    requireSimulationCondition(failures, candidate.has_value(), "Two curved portions transfer to a single moving part");
    if (!candidate) {
        return;
    }
    const auto& part = candidate->movingParts.at(holder);
    const auto sample = sampleMaterial(*candidate, {}, destination).value();
    requireSimulationCondition(failures,
                               part.portions.size() == 2 && sample.shares.size() == 2 && sample.contacts.size() == 1 &&
                                   candidate->history.size() == 2,
                               "Both halves and their contact survive");
    requireSimulationNear(failures, "Rotated contact", areaOf(sample), areaOf(initial), 1.e-11, "m²");
    for (const auto& event : candidate->history) {
        const auto& before = portionAt(original, event.route.source);
        const auto& carried = portionAt(*candidate, event.route.recipient);
        const auto& retained = portionAt(*candidate, event.route.source);
        requireSimulationCondition(
            failures,
            carried.balance == event.amount && retained.balance.mass + carried.balance.mass == before.balance.mass &&
                retained.balance.enthalpy + carried.balance.enthalpy == before.balance.enthalpy &&
                carried.origin == before.origin && carried.identifier != before.identifier &&
                carried.identifier == event.recipientIdentifier && carried.composition == before.composition,
            "The exact debit becomes stock with traceable provenance");
        requireSimulationNear(failures, "Prescribed work", event.externalWorkJoules,
                              3. * event.recipientCenterMeters.coordinateY * massKilograms(event.amount), 1.e-12, "J");
    }
    const auto onSite =
        prepareTransfers(original, std::array{TransferInterval{0., 1., {{source, source, {}, holder}}}}, potential);
    requireSimulationCondition(failures, onSite && sampleMaterial(*onSite, {}, source)->shares.size() == 2,
                               "A moving owner occupying its former fixed site is visible through the vacated insert");
    const auto returned = prepareTransfers(*candidate, std::array{TransferInterval{0., 2., {attach}}}, potential);
    requireSimulationCondition(failures, returned && returned->movingParts.empty() && returned->partIndex.empty(),
                               "A moving parcel reattaches to the empty source");
    if (!returned) {
        return;
    }
    const auto restored = sampleMaterial(*returned, {}, source).value();
    requireSimulationNear(failures, "Restored curved area", areaOf(restored), areaOf(initial), 1.e-11, "m²");
    for (const auto& event : candidate->history) {
        const auto view = materialAt(*returned, event.origin);
        requireSimulationCondition(failures,
                                   view.portions.size() == 2 &&
                                       view.portions[1].identifier == event.recipientIdentifier &&
                                       view.portions[1].balance == event.amount,
                                   "Reattachment preserves the complete moving stock");
    }
}

void checkRollback(int& failures) {
    const auto original = stocks();
    TransferInterval first{1.e17, .125, {lift}};
    first.partition = VolumePartition{{middle, Division::Horizontal}};
    const auto expected = prepareTransfers(original, std::array{first}, potential);
    if (!expected) {
        requireSimulationCondition(failures, false, "Valid refined interval");
        return;
    }
    const auto rejected = [&](MaterialMove second) {
        return !prepareTransfers(original, std::array{first, TransferInterval{1.e17, .25, {second}}}, potential);
    };
    requireSimulationCondition(failures, rejected(lift), "Failure after a complete private interval discards both");
    int checks = 0;
    requireSimulationCondition(failures,
                               !prepareTransfers(original, std::array{first}, potential,
                                                 [&] {
                                                     return ++checks == 2;
                                                 }) &&
                                   checks == 2,
                               "Cancellation after one completed interval");
    auto duplicate = first;
    duplicate.moves.push_back(lift);
    duplicate.moves.back().recipient.centerMeters.coordinateY = 3.;
    requireSimulationCondition(failures, !prepareTransfers(original, std::array{duplicate}, potential),
                               "Overlapping withdrawals reject the entire batch");
    auto occupied = first;
    occupied.moves.front().recipient = {{radius + 1., 0., 0.}, axes, .125};
    requireSimulationCondition(failures, !prepareTransfers(original, std::array{occupied}, potential),
                               "Existing occupied space cannot be overwritten");
    requireSimulationCondition(
        failures, !prepareTransfers(*expected, std::array{TransferInterval{1.e17, .125, {attach}}}, potential),
        "The same physical instant cannot be applied twice");
    const auto replay =
        prepareTransfers(original, std::array{first, TransferInterval{1.e17, .25, {attach}}}, potential);
    requireSimulationCondition(failures,
                               replay && replay->history.size() == 4 && replay->history[0].localSeconds == .125 &&
                                   replay->history[2].localSeconds == .25 &&
                                   replay->history[0].recipientIdentifier == expected->history[0].recipientIdentifier &&
                                   original.history.empty() && original.partition.empty() && original.layouts.empty() &&
                                   original.movingParts.empty(),
                               "Retry keeps sub-second order at geological time and leaves the input intact");
}

void checkPendingInterval(int& failures) {
    auto original = stock();
    constexpr VolumeAddress above{centerBlock, {1, 1, 2}};
    for (const auto& site : {middle, above}) {
        if (!assignMaterial(original, site, std::array{portion(site)})) {
            throw std::runtime_error("Missing face endpoint");
        }
    }
    FaceProposal contact{{{middle, 0}, {above, 0}}, middle, above, 5, {0, 3, {-3, 0, 0}}, 2, 0, 1,
                         FaceChannel::Contact};
    auto mirrored = contact;
    std::swap(mirrored.sourceCell, mirrored.recipientCell);
    std::swap(mirrored.route.source, mirrored.route.recipient);
    mirrored.sourceSide = 4;
    mirrored.amount = {0, -3, {3, 0, 0}};
    requireSimulationCondition(
        failures, !prepareTransfers(original, std::array{TransferInterval{0., 1., {}, {contact, mirrored}}}, potential),
        "The same heat and impulse reported from both sides cannot be posted twice");
    TransferInterval coverage{0., 1., {}, {contact}};
    mirrored.withheldBits = 0;
    for (unsigned child = 0; child < 4; ++child) {
        mirrored.sourceCell = childVolume(above, Division::Horizontal, child);
        coverage.faces.push_back(mirrored);
    }
    const auto fine = prepareTransfers(original, std::array{coverage}, potential);
    requireSimulationCondition(failures,
                               fine && fine->history.size() == 4 && fine->faceContinuation.remainders.empty() &&
                                   portionAt(*fine, {middle, 0}).balance.enthalpy ==
                                       portionAt(original, {middle, 0}).balance.enthalpy - 12,
                               "Fine signed contacts from the other side replace the entire coarse estimate");
    TransferInterval pending{0., 1., {}, {contact}};
    pending.partition = VolumePartition{{above, Division::Horizontal}};
    pending.faces.front().recipientCell = childVolume(above, Division::Horizontal, 0);
    const auto held = prepareTransfers(original, std::array{pending}, potential).value();
    requireSimulationCondition(failures,
                               held.history.empty() && held.faceContinuation.remainders.size() == 1 &&
                                   !prepareTransfers(held, std::array{pending}, potential),
                               "A sub-quantum interval still consumes its instant exactly once");
    contact.amount = {0, 1, {-1, 0, 0}};
    TransferInterval release{0., 2., {}, {contact}, VolumePartition{}};
    const auto stopped = prepareTransfers(held, std::array{release}, potential, [calls = 0]() mutable {
        return ++calls == 2;
    });
    const auto invalid = prepareTransfers(held, std::array{release, TransferInterval{0., 3., {lift}}}, potential);
    const auto retry = prepareTransfers(held, std::array{release}, potential).value();
    requireSimulationCondition(
        failures,
        !stopped && !invalid && held.history.empty() && held.partition.size() == 1 &&
            held.faceContinuation.remainders.size() == 1 && original.partition.empty() &&
            original.faceContinuation.remainders.empty(),
        "Cancellation and failure preserve the signed tails and topology of the last accepted snapshot");
    requireSimulationCondition(failures,
                               retry.history.size() == 1 &&
                                   retry.history.front().amount == MaterialBalance{0, 4, {-4, 0, 0}} &&
                                   retry.faceContinuation.remainders.empty() && retry.partition.empty(),
                               "A retry coarsens the face and spends the original tail once");
}

void checkArrest(int& failures) {
    auto inventory = stock();
    if (!assignMaterial(inventory, middle, {})) {
        throw std::runtime_error("Missing holder space");
    }
    MovingPart moving{};
    auto entry = portion(middle);
    entry.portion.balance = makeBalance(2., 21., {2., 0., 0.}).value();
    moving.portions.push_back(entry);
    moving.layout.patches.push_back({{}, .125, {{0}}});
    const auto spin = makeAngularMomentum({0., 0., .0625}).value();
    moving.angularMomentum = spin;
    if (!assignPart(inventory, holder, std::move(moving))) {
        throw std::runtime_error("Cannot place initial holder");
    }
    MaterialMove placement{{{}, axes, .125}, {{1., 0., 0.}, axes, .125}, holder};
    const auto attempt = [&] {
        return prepareTransfers(inventory, std::array{TransferInterval{0., 1., {placement}}}, potential);
    };
    requireSimulationCondition(failures,
                               !attempt() && inventory.movingParts.at(holder).angularMomentum == spin &&
                                   inventory.movingParts.at(holder).portions.front().portion.balance ==
                                       entry.portion.balance,
                               "Spin cannot silently vanish at a fixed site");
    placement.arrestOnAttachment = true;
    const auto result = attempt();
    requireSimulationCondition(failures, result.has_value(), "Explicit external arrest is accounted");
    if (!result) {
        return;
    }
    const auto& event = result->history.front();
    requireSimulationNear(failures, "External arrest work", event.externalWorkJoules,
                          -1. - .5 * .0625 * .0625 / (2. * .125 * .125 / 6.), 1.e-10, "J");
    requireSimulationNear(failures, "Angular impulse", event.angularImpulseKilogramSquareMetersPerSecond.coordinateZ,
                          -.0625, 1.e-12, "kg m²/s");
    requireSimulationNear(failures, "Linear impulse", event.impulseKilogramMetersPerSecond.coordinateX, -2., 1.e-12,
                          "kg m/s");
}
} // namespace

int runMaterialTransferTests() {
    int failures = 0;
    checkRoundTrip(failures);
    checkRollback(failures);
    checkPendingInterval(failures);
    checkArrest(failures);
    return failures;
}
} // namespace derivean::simulation::test
