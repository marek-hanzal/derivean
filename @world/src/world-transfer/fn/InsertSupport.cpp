#include "world-transfer/fn/InsertSupport.hpp"
#include "world-cut/fn/CarriedCut.hpp"
#include "world-layout/fn/MaterialWindow.hpp"
#include "world-transfer/fn/Parcel.hpp"
#include "world-voxel/fn/IntersectCube.hpp"
#include <algorithm>
#include <cmath>

namespace derivean::world {

double insertVolumeCubicMeters(const MaterialInventory& inventory, const MetricCube& cube, const VoxelPart& root,
                               const std::optional<CarriedCut>& cut, bool other) {
    if (!cut) {
        return other ? 0. : root.volumeCubicMeters;
    }
    auto window = materialWindow(inventory, cube, root.address);
    auto boundary = *cut;
    if (other) {
        boundary.inside = !boundary.inside;
    }
    window.cuts.push_back(positionedCut(boundary, {cube.centerMeters, cube.axes}, cube.centerMeters));
    return intersection::windowVolume(window, cube);
}

bool validInsertSupports(const MaterialInventory& inventory, const VolumeAddress& root, const MaterialLayout& layout) {
    for (const auto& insert : layout.inserts) {
        const auto& cube = insert.cube;
        const auto geometry = intersectCube(*inventory.grid, {}, cube);
        if (!geometry || geometry->outsideCubicMeters) {
            return false;
        }
        const auto parts = materialParts(inventory, cube, geometry->parts);
        if (!parts) {
            return false;
        }
        const auto part = std::ranges::find(*parts, root, &VoxelPart::address);
        if (part == parts->end()) {
            return false;
        }
        // A newly exposed sliver must belong to this same insert, even
        // below the relative volume tolerance of the original fragment.
        for (const auto& fragment : *parts) {
            if (fragment.address == root) {
                continue;
            }
            const auto sibling = inventory.layouts.find(fragment.address);
            if (sibling == inventory.layouts.end() ||
                std::ranges::none_of(sibling->second.inserts, [&](const MaterialInsert& other) {
                    return transfer::sameSite(other.cube, cube);
                })) {
                return false;
            }
        }
        const auto matches = [&](const MaterialFill& fill, bool other) {
            if (fill.ordinals.empty()) {
                return true;
            }
            const double volume = insertVolumeCubicMeters(inventory, cube, *part, insert.cut, other);
            // Use the same relative closure budget as the voxel intersection.
            return std::isfinite(volume) && volume > 0. && std::ranges::all_of(fill.ordinals, [&](auto ordinal) {
                       return ordinal < layout.supportCubicMeters.size() &&
                              std::abs(layout.supportCubicMeters[ordinal] - volume) <= 1.e-9 * volume;
                   });
        };
        if (!matches(insert.fill, false) || !matches(insert.other, true)) {
            return false;
        }
    }
    return true;
}
} // namespace derivean::world
