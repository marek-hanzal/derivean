#pragma once

#include "world-layout/fn/Layout.hpp"
#include "world-material/schema/MaterialInventory.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include "world-volume/fn/Partition.hpp"

#include <algorithm>
#include <optional>
#include <set>
#include <span>

namespace derivean::simulation::planet {

// Face transfers record leaves at the time of the transfer. Reconstruct only
// the path to each leaf so a later refinement or merge cannot change history.
[[nodiscard]] inline bool transferCellContains(const world::WorldGrid& grid, const world::VolumeAddress& cell,
                                               world::Vector3Double position) {
    if (!world::validAddress(grid, cell)) {
        return false;
    }
    const double radius = world::computeVectorLength(position);
    const auto direction = radius == 0. ? world::Vector3Double{1., 0., 0.} : position;
    world::VolumePartition partition;
    auto ancestor = world::baseVolume(cell);
    for (unsigned level = cell.horizontalLevel; level > 0; --level) {
        partition.emplace(ancestor, world::Division::Horizontal);
        const auto across = (cell.offset[0] >> (level - 1)) & 1u;
        const auto up = (cell.offset[1] >> (level - 1)) & 1u;
        ancestor = world::childVolume(ancestor, world::Division::Horizontal, across + 2 * up);
    }
    for (unsigned level = cell.depthLevel; level > 0; --level) {
        partition.emplace(ancestor, world::Division::Depth);
        ancestor = world::childVolume(ancestor, world::Division::Depth, (cell.offset[2] >> (level - 1)) & 1u);
    }
    const auto sample = world::sampleVolume(grid, partition, direction, grid.planetRadiusMeters - radius);
    return sample && sample->address == cell;
}

[[nodiscard]] inline bool transferTouches(const world::WorldGrid& grid, const world::MaterialTransferEvent& event,
                                          world::Vector3Double position) {
    if (event.source.edgeMeters > 0.) {
        return world::localPointInCube(event.source, position) || world::localPointInCube(event.recipient, position);
    }
    const auto contains = [&](const auto& cell) {
        return transferCellContains(grid, cell, position);
    };
    return std::ranges::any_of(event.sourceCells, contains) || std::ranges::any_of(event.recipientCells, contains);
}

[[nodiscard]] inline std::span<const world::MaterialTransferEvent> latestMaterialTransfers(
    const world::MaterialInventory& inventory) {
    const auto& history = inventory.history;
    auto first = history.size();
    while (first && history[first - 1].epochSeconds == history.back().epochSeconds &&
           history[first - 1].localSeconds == history.back().localSeconds) {
        --first;
    }
    return std::span(history).subspan(first);
}

// The history records the entire edited site. An identifier instead follows its descendants
// across locations, including the entry that first created that identifier.
inline void visitMaterialTransfers(const world::MaterialInventory& inventory, world::Vector3Double position,
                                   std::optional<std::uint64_t> identifier, const auto& visit) {
    std::set<std::uint64_t> lineage;
    if (identifier) {
        lineage.insert(*identifier);
    }
    for (const auto& event : inventory.history) {
        if (identifier) {
            if (!lineage.contains(event.sourceIdentifier) && !lineage.contains(event.recipientIdentifier)) {
                continue;
            }
            // A contact can transfer momentum without creating a material descendant.
            if (event.amount.mass > 0) {
                lineage.insert(event.recipientIdentifier);
            }
        } else if (!transferTouches(*inventory.grid, event, position)) {
            continue;
        }
        visit(event);
    }
}

} // namespace derivean::simulation::planet
