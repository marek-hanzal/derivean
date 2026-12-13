#include "world-balance/fn/Posting.hpp"

#include "world-material/fn/Inventory.hpp"

namespace derivean::world {
namespace {

// Coarser resolution affects release only. Keep the signed tail in the original units,
// so a later quantum change does not rescale or discard a remainder.
bool settle(QuantityCount& source, QuantityCount& recipient, QuantityCount requested, QuantityCount& pending,
            QuantityCount& posted, UnsignedCount mask) noexcept {
    QuantityCount total{};
    if (__builtin_add_overflow(requested, pending, &total)) {
        return false;
    }
    const auto raw = static_cast<UnsignedCount>(total);
    const auto tail = static_cast<QuantityCount>((total < 0 ? -raw : raw) & mask);
    pending = total < 0 ? -tail : tail;
    posted = total - pending;
    return !__builtin_sub_overflow(source, posted, &source) && !__builtin_add_overflow(recipient, posted, &recipient);
}

MaterialBalance& writableBalance(MaterialInventory& inventory, const MaterialView& view, std::size_t ordinal) {
    auto& block = writableBlock(inventory, view.owner);
    return block.portions[view.first + ordinal].balance;
}

} // namespace

std::optional<MaterialBalance> postBalance(MaterialInventory& inventory, const TransferRoute& route,
                                           const MaterialBalance& request, unsigned withheldBits) {
    const auto& from = route.source;
    const auto& to = route.recipient;
    const bool parcel = request.mass > 0;
    if (from == to || withheldBits > 126 || request.mass < 0 || (parcel && withheldBits != 0)) {
        return {};
    }
    // Transfers involving mobile stock also need a spatial edit. Never fall back to a touched root.
    const auto* source = std::get_if<VolumeAddress>(&from.owner);
    const auto* recipient = std::get_if<VolumeAddress>(&to.owner);
    if (!source || !recipient) {
        return {};
    }
    const auto sourceView = materialAt(inventory, *source);
    const auto recipientView = materialAt(inventory, *recipient);
    if (sourceView.owner != *source || recipientView.owner != *recipient ||
        from.ordinal >= sourceView.portions.size() || to.ordinal >= recipientView.portions.size() ||
        definitionAt(sourceView, from.ordinal).identity != definitionAt(recipientView, to.ordinal).identity) {
        return {};
    }
    const auto& sourcePortion = sourceView.portions[from.ordinal];
    const auto& recipientPortion = recipientView.portions[to.ordinal];
    if (sourcePortion.composition != recipientPortion.composition) {
        return {};
    }
    // A caller can pass a key from remainders. Resolve both destinations before erasing that key.
    auto& sourceBalance = writableBalance(inventory, sourceView, from.ordinal);
    auto& recipientBalance = writableBalance(inventory, recipientView, to.ordinal);
    auto debit = sourceBalance;
    auto credit = recipientBalance;
    auto& remainders = inventory.remainders;
    // A parcel carries exactly its own internal energy and momentum. Independent flux tails
    // on the same route must wait for another mass-free posting.
    const auto previous = parcel ? remainders.end() : remainders.find(route);
    auto pending = previous == remainders.end() ? MaterialBalance{} : previous->second;
    const auto mask = (UnsignedCount{1} << withheldBits) - 1;
    MaterialBalance posted;
    // Keep both existing portions valid. Exhaustion requires replacing the range and its ownership.
    posted.mass = request.mass;
    if (pending.mass != 0 || debit.mass <= posted.mass ||
        __builtin_sub_overflow(debit.mass, posted.mass, &debit.mass) ||
        __builtin_add_overflow(credit.mass, posted.mass, &credit.mass) ||
        !settle(debit.internalEnergy, credit.internalEnergy, request.internalEnergy, pending.internalEnergy,
                posted.internalEnergy, mask)) {
        return {};
    }
    for (std::size_t axis = 0; axis < posted.momentum.size(); ++axis) {
        if (!settle(debit.momentum[axis], credit.momentum[axis], request.momentum[axis], pending.momentum[axis],
                    posted.momentum[axis], mask)) {
            return {};
        }
    }

    // Allocate before the two non-throwing assignments. A rejected transfer leaves no new entry.
    if (pending != MaterialBalance{}) {
        remainders.insert_or_assign(route, pending);
    } else if (previous != remainders.end()) {
        remainders.erase(previous);
    }
    sourceBalance = debit;
    recipientBalance = credit;
    return posted;
}

} // namespace derivean::world
