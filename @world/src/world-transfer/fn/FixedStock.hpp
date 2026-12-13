#pragma once
#include "world-body/fn/Ownership.hpp"
#include "world-material/fn/TransportedStock.hpp"
#include "world-transfer/fn/Parcel.hpp"
#include "world-volume/fn/Volume.hpp"
#include <algorithm>

namespace derivean::world::transfer {

inline std::vector<MaterialContribution> fixedStock(const MaterialView& view) {
    std::vector<MaterialContribution> portions;
    portions.reserve(view.portions.size() + 1);
    for (std::size_t ordinal = 0; ordinal < view.portions.size(); ++ordinal) {
        portions.push_back({definitionAt(view, ordinal).identity, view.portions[ordinal]});
    }
    return portions;
}

inline MaterialLayout& editLayout(MaterialInventory& inventory, const MaterialView& view) {
    auto found = inventory.layouts.find(view.owner);
    if (found != inventory.layouts.end()) {
        return found->second;
    }
    const auto frame = ownerFrame(inventory, view.owner);
    MaterialLayout layout{frame.originMeters, frame.axes, {}, {}};
    for (std::size_t index = 0; index < view.portions.size(); ++index) {
        if (!isAdvected(view.portions[index])) {
            layout.background.ordinals.push_back(index);
        }
        layout.supportCubicMeters.push_back(volumeCubicMeters(*inventory.grid, view.owner));
    }
    return inventory.layouts.emplace(view.owner, std::move(layout)).first->second;
}

inline MaterialInsert* insertAt(MaterialLayout& layout, const MetricCube& cube) {
    for (auto& insert : layout.inserts) {
        if (sameSite(insert.cube, cube)) {
            return &insert;
        }
        if (overlaps(cube, insert.cube)) {
            return nullptr;
        }
    }
    return &layout.inserts.emplace_back(MaterialInsert{cube});
}
} // namespace derivean::world::transfer
