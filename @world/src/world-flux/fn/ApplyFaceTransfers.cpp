#include "world-flux/fn/ReconcileFaces.hpp"

#include "world-balance/fn/Quantities.hpp"
#include "world-body/fn/Ownership.hpp"
#include "world-volume/fn/Partition.hpp"

#include <algorithm>
#include <limits>

namespace derivean::world {
namespace {

using RootUpdates = std::map<VolumeAddress, std::vector<MaterialContribution>>;

auto& contributions(const MaterialInventory& inventory, RootUpdates& updates, const VolumeAddress& cell) {
    const auto root = baseVolume(cell);
    auto [destination, created] = updates.try_emplace(root);
    if (created) {
        const auto view = materialAt(inventory, root);
        for (std::size_t index = 0; index < view.portions.size(); ++index) {
            destination->second.push_back({definitionAt(view, index).identity, view.portions[index]});
        }
    }
    return destination->second;
}

bool change(MaterialBalance& balance, const MaterialBalance& amount, bool debit) {
    const auto post = [debit](QuantityCount& current, QuantityCount difference) {
        return !(debit ? __builtin_sub_overflow(current, difference, &current)
                       : __builtin_add_overflow(current, difference, &current));
    };
    for (unsigned axis = 0; axis < 3; ++axis) {
        if (!post(balance.momentum[axis], amount.momentum[axis])) {
            return false;
        }
    }
    return post(balance.internalEnergy, amount.internalEnergy) && post(balance.mass, amount.mass) && balance.mass >= 0;
}

MaterialTransferEvent eventFor(const MaterialInventory& inventory, const FaceProposal& transfer) {
    const auto& original = portionAt(inventory, transfer.route.source);
    MaterialTransferEvent event{};
    event.route = transfer.route;
    event.sourceIdentifier = original.identifier;
    const auto& recipient = portionAt(inventory, transfer.route.recipient);
    event.recipientIdentifier = recipient.identifier;
    event.recipientMaterial = identityAt(inventory, transfer.route.recipient);
    event.recipientComposition = recipient.composition;
    event.material = identityAt(inventory, transfer.route.source);
    event.origin = original.origin;
    event.originEvent = original.originEvent;
    event.composition = original.composition;
    event.amount = transfer.amount;
    event.sourceCells.push_back(transfer.sourceCell);
    event.recipientCells.push_back(transfer.recipientCell);
    return event;
}

Vector3Double velocity(const MaterialBalance& portion) {
    return scaleVector(momentumKilogramMetersPerSecond(portion), 1. / massKilograms(portion));
}

bool postAdvection(MaterialInventory& working, RootUpdates& updates, const FaceProposal& transfer) {
    auto& donor = contributions(working, updates, transfer.sourceCell).at(transfer.route.source.ordinal);
    auto& receiver = contributions(working, updates, transfer.recipientCell);
    auto parcel = donor;
    const auto before = donor.portion.balance;
    auto& after = donor.portion.balance;
    if (working.nextIdentifier == std::numeric_limits<std::uint64_t>::max() || !change(after, transfer.amount, true) ||
        (!after.mass && after != MaterialBalance{})) {
        return false;
    }
    parcel.portion.identifier = working.nextIdentifier++;
    parcel.portion.balance = transfer.amount;
    auto event = eventFor(working, transfer);
    event.recipientIdentifier = parcel.portion.identifier;
    event.recipientMaterial = parcel.identity;
    event.recipientComposition = parcel.portion.composition;
    if (after.mass) {
        // The sum of kinetic energies changes only by the relative kinetic
        // energy of the two rounded shares, never a difference of global totals.
        const auto relative = subtractVectors(velocity(after), velocity(transfer.amount));
        event.kineticEnergyChangeJoules = .5 * massKilograms(after) / massKilograms(before) *
                                          massKilograms(transfer.amount) * computeVectorLengthSquared(relative);
    } else {
        working.faceContinuation.nextOutlet.erase(donor.portion.identifier);
    }
    receiver.push_back(std::move(parcel));
    working.history.push_back(std::move(event));
    return true;
}

bool postContact(MaterialInventory& working, RootUpdates& updates, const FaceProposal& transfer) {
    auto& source =
        contributions(working, updates, transfer.sourceCell).at(transfer.route.source.ordinal).portion.balance;
    auto& target =
        contributions(working, updates, transfer.recipientCell).at(transfer.route.recipient.ordinal).portion.balance;
    if (!source.mass || !target.mass) {
        return false;
    }
    auto event = eventFor(working, transfer);
    const auto impulse = momentumKilogramMetersPerSecond(transfer.amount);
    const auto relative = subtractVectors(velocity(target), velocity(source));
    event.impulseKilogramMetersPerSecond = impulse;
    event.kineticEnergyChangeJoules =
        computeDotProduct(impulse, relative) +
        .5 * computeVectorLengthSquared(impulse) * (1. / massKilograms(source) + 1. / massKilograms(target));
    if (!change(source, transfer.amount, true) || !change(target, transfer.amount, false)) {
        return false;
    }
    working.history.push_back(std::move(event));
    return true;
}

} // namespace

bool applyFaceTransfers(MaterialInventory& candidate, std::span<const FaceProposal> proposals) {
    if (proposals.empty()) {
        return true;
    }
    auto result = reconcileFaces(candidate, candidate.faceContinuation, proposals);
    if (!result) {
        return false;
    }
    if (result->accepted.empty()) {
        candidate.faceContinuation = std::move(result->continuation);
        return true;
    }

    auto working = candidate;
    working.faceContinuation = std::move(result->continuation);
    RootUpdates updates;
    for (const auto& transfer : result->accepted) {
        if (transfer.channel == FaceChannel::Advection && !postAdvection(working, updates, transfer)) {
            return false;
        }
    }
    // A separate impulse acts on the material remaining at the interface.
    // It may not disappear into, or spend, newly arriving material.
    for (const auto& transfer : result->accepted) {
        if (transfer.channel == FaceChannel::Contact && !postContact(working, updates, transfer)) {
            return false;
        }
    }
    for (auto& [root, portions] : updates) {
        std::erase_if(portions, [](const auto& entry) {
            return entry.portion.balance.mass == 0;
        });
        if (!replaceMaterial(working, root, portions, portions.size() > 1)) {
            return false;
        }
    }
    for (auto index = candidate.history.size(); index < working.history.size(); ++index) {
        auto& event = working.history[index];
        const auto& recipients = updates.at(std::get<VolumeAddress>(event.route.recipient.owner));
        const auto found = std::ranges::find_if(recipients, [&](const auto& entry) {
            return entry.portion.identifier == event.recipientIdentifier;
        });
        if (found == recipients.end()) {
            return false;
        }
        event.route.recipient.ordinal = found - recipients.begin();
    }
    candidate = std::move(working);
    return true;
}
} // namespace derivean::world
