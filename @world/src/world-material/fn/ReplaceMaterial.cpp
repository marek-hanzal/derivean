#include "world-material/fn/StoreRange.hpp"
#include <algorithm>
#include <limits>
#include <set>

namespace derivean::world {
namespace {
// An old #414 remainder cannot be redirected to another portion by compacting its block.
bool remap(MaterialInventory& inventory, const MaterialView& previous,
           std::span<const MaterialContribution> contributions) {
    if (inventory.remainders.empty()) {
        return true;
    }
    const auto adjust = [&](PortionAddress& address) {
        if (address.owner != MaterialOwner{previous.owner}) {
            return true;
        }
        if (address.ordinal >= previous.portions.size()) {
            return false;
        }
        const auto identifier = previous.portions[address.ordinal].identifier;
        const auto found = std::ranges::find_if(contributions, [&](const auto& entry) {
            return entry.portion.identifier == identifier;
        });
        if (found == contributions.end()) {
            return false;
        }
        address.ordinal = found - contributions.begin();
        return true;
    };
    decltype(inventory.remainders) updated;
    for (const auto& [key, amount] : inventory.remainders) {
        auto route = key;
        if (!adjust(route.source) || !adjust(route.recipient) || !updated.emplace(route, amount).second) {
            return false;
        }
    }
    inventory.remainders.swap(updated);
    return true;
}
} // namespace

bool replaceMaterial(MaterialInventory& inventory, const VolumeAddress& address,
                     std::span<const MaterialContribution> contributions, bool mixed) {
    const auto previous = materialAt(inventory, address);
    if (!previous.block || previous.owner != address || previous.state == MaterialState::Unavailable ||
        (mixed && contributions.size() < 2)) {
        return false;
    }
    std::set<std::uint64_t> identifiers;
    for (const auto& contribution : contributions) {
        const auto identifier = contribution.portion.identifier;
        if (!validContribution(inventory, contribution) ||
            (identifier && (identifier >= inventory.nextIdentifier || !identifiers.insert(identifier).second))) {
            return false;
        }
        // Repacking can change the local ordinal, never reinterpret an existing stock under another material law.
        const auto found = std::ranges::find(previous.portions, identifier, &MaterialPortion::identifier);
        if (found != previous.portions.end() &&
            (definitionAt(previous, found - previous.portions.begin()).identity != contribution.identity ||
             found->composition != contribution.portion.composition)) {
            return false;
        }
    }
    for (const auto& portion : previous.portions) {
        if (identifiers.contains(portion.identifier)) {
            continue;
        }
        for (const auto& [route, amount] : inventory.faceContinuation.remainders) {
            if (route.source == portion.identifier || route.recipient == portion.identifier) {
                return false;
            }
        }
    }
    const auto newIdentifiers = contributions.size() - identifiers.size();
    if (newIdentifiers > std::numeric_limits<std::uint64_t>::max() - inventory.nextIdentifier ||
        !remap(inventory, previous, contributions)) {
        return false;
    }
    for (const auto& portion : previous.portions) {
        if (!identifiers.contains(portion.identifier)) {
            inventory.faceContinuation.nextOutlet.erase(portion.identifier);
        }
    }
    auto& block = writableBlock(inventory, address);
    const auto count = previous.portions.size();
    const auto first = previous.first;
    const auto remove = [=](auto& entries) {
        entries.erase(entries.begin() + first, entries.begin() + first + count);
    };
    remove(block.portions);
    std::visit(remove, block.codes);
    for (auto& range : block.ranges) {
        if (range.first > first) {
            range.first -= count;
        }
    }
    block.ranges[static_cast<std::size_t>(address.root[1]) * inventory.grid->panelWidth + address.root[0]] = {};
    return storage::storeRange(inventory, address, contributions, mixed);
}
} // namespace derivean::world
