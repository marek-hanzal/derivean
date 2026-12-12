#pragma once

#include "world-volume/fn/Volume.hpp"

#include <cmath>

namespace derivean::world {

[[nodiscard]] inline unsigned levelAlong(const VolumeAddress& address, unsigned axis) noexcept {
    return axis == 2 ? address.depthLevel : address.horizontalLevel;
}

[[nodiscard]] inline VolumeAddress baseVolume(const VolumeAddress& address) noexcept {
    return {address.block, address.root};
}

[[nodiscard]] inline VolumeAddress childVolume(VolumeAddress parent, Division division, unsigned child) noexcept {
    if (division == Division::Depth) {
        ++parent.depthLevel;
        parent.offset[2] = parent.offset[2] * 2 + child;
    } else {
        ++parent.horizontalLevel;
        parent.offset[0] = parent.offset[0] * 2 + (child & 1u);
        parent.offset[1] = parent.offset[1] * 2 + (child >> 1u);
    }
    return parent;
}

[[nodiscard]] inline VolumeAddress locateLeaf(const VolumePartition& partition, VolumeAddress root,
                                              const std::array<double, 3>& local) {
    for (;;) {
        const auto found = partition.find(root);
        if (found == partition.end()) {
            return root;
        }
        const auto upper = [&](unsigned axis) {
            const auto middle = std::ldexp(root.offset[axis] + 0.5, -static_cast<int>(levelAlong(root, axis)));
            return static_cast<unsigned>(local[axis] >= middle);
        };
        const auto division = found->second;
        root = childVolume(root, division, division == Division::Depth ? upper(2) : upper(0) + 2 * upper(1));
    }
}

[[nodiscard]] inline bool isLeaf(const VolumePartition& partition, const VolumeAddress& address) {
    std::array<double, 3> point{};
    for (unsigned axis = 0; axis < 3; ++axis) {
        point[axis] = std::ldexp(address.offset[axis] + 0.5, -static_cast<int>(levelAlong(address, axis)));
    }
    return locateLeaf(partition, baseVolume(address), point) == address;
}

} // namespace derivean::world
