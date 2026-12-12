#include "world-archive/fn/ValidateInventory.hpp"
#include "world-archive/fn/Encoding.hpp"
#include "world-body/fn/Ownership.hpp"
#include "world-layout/fn/PatchGeometry.hpp"
#include "world-volume/fn/Partition.hpp"
#include <algorithm>

namespace derivean::world::archive {
namespace {
void checkPortion(const MaterialInventory& inventory, const MaterialPortion& portion) {
    require(portion.identifier && portion.identifier < inventory.nextIdentifier && validPortion(inventory, portion),
            "Invalid checkpoint portion");
}

void checkLayout(const MaterialLayout& layout, std::size_t count) {
    const auto check = [&](const MaterialFill& fill) {
        require(validFill(fill, count, MaterialState::Separate), "Invalid checkpoint fill");
    };
    check(layout.background);
    for (const auto& patch : layout.patches) {
        check(patch.fill);
        check(patch.other);
    }
    for (const auto& insert : layout.inserts) {
        check(insert.fill);
        check(insert.other);
    }
    require(layout.supportCubicMeters.size() == count, "Invalid checkpoint support");
}
} // namespace

void validateBlock(const MaterialInventory& inventory, const MaterialBlock& block) {
    const auto width = inventory.grid->panelWidth;
    require(block.ranges.size() == width * width, "Wrong checkpoint block width");
    for (auto index : block.palette) {
        require(index < inventory.definitions.size(), "Unknown checkpoint palette entry");
    }
    std::visit(
        [&](const auto& codes) {
            require(codes.size() == block.portions.size(), "Missing checkpoint codes");
            for (auto code : codes) {
                require(code > 0 && code <= block.palette.size(), "Invalid checkpoint code");
            }
        },
        block.codes);
    for (const auto& portion : block.portions) {
        checkPortion(inventory, portion);
    }
    std::vector<std::uint8_t> assigned(block.portions.size());
    std::size_t covered = 0;
    for (const auto& range : block.ranges) {
        const auto count = range.count;
        const bool valid = count == 0 ? range.state == MaterialState::Unavailable || range.state == MaterialState::Empty
                           : count == 1
                               ? range.state == MaterialState::Single
                               : range.state == MaterialState::Mixture || range.state == MaterialState::Separate;
        require(valid && range.first <= assigned.size() && count <= assigned.size() - range.first,
                "Invalid checkpoint range");
        for (auto index = range.first; index < range.first + count; ++index) {
            require(!assigned[index], "Overlapping checkpoint ranges");
            assigned[index] = 1;
        }
        covered += count;
    }
    require(covered == assigned.size(), "Orphaned checkpoint portions");
}

void validateMetadata(const MaterialInventory& inventory) {
    const auto& grid = *inventory.grid;
    require(
        inventory.nextIdentifier &&
            makeInventory(inventory.grid, inventory.definitions, inventory.compositions, inventory.events).has_value(),
        "Invalid checkpoint catalog");
    const auto known = [&](const MaterialIdentity& identity) {
        require(std::ranges::find(inventory.definitions, identity, &MaterialDefinition::identity) !=
                    inventory.definitions.end(),
                "Unknown material identity");
    };
    require(validPartition(grid, inventory.partition), "Invalid checkpoint subdivision");
    for (const auto& [root, layout] : inventory.layouts) {
        const auto view = materialAt(inventory, root);
        require(view.state != MaterialState::Unavailable && root == view.owner, "Missing layout owner");
        checkLayout(layout, view.portions.size());
    }
    for (const auto& [identity, part] : inventory.movingParts) {
        checkLayout(part.layout, part.portions.size());
        for (const auto& contribution : part.portions) {
            checkPortion(inventory, contribution.portion);
            known(contribution.identity);
        }
        for (const auto& root : part.indexedRoots) {
            require(inventory.partIndex.contains(root), "Missing moving owner index");
        }
    }
    for (const auto& [root, entries] : inventory.partIndex) {
        require(validAddress(grid, root), "Invalid moving owner address");
        for (const auto& entry : entries) {
            const auto& part = inventory.movingParts.at(entry.part);
            require(entry.patch < part.layout.patches.size() &&
                        std::ranges::find(part.indexedRoots, root) != part.indexedRoots.end(),
                    "Invalid moving owner reference");
        }
    }
    for (const auto& [route, balance] : inventory.remainders) {
        static_cast<void>(portionAt(inventory, route.source));
        static_cast<void>(portionAt(inventory, route.recipient));
    }
    for (const auto& event : inventory.history) {
        known(event.material);
        require(event.composition < inventory.compositions.size() && event.originEvent < inventory.events.size() &&
                    validAddress(grid, event.origin),
                "Invalid checkpoint history");
    }
}
} // namespace derivean::world::archive
