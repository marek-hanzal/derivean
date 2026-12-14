#pragma once

#include "material-geometry/schema/SpaceBox.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include <array>
#include <cstddef>
#include <span>
#include <vector>

namespace derivean::engine::test::spatialAccuracy::refinementControl {
struct PartitionGeometry {
    std::size_t splitParents{};
    bool introducedInteriorX{};
    std::vector<std::array<double, 2>> footprints;
};

[[nodiscard]] bool hasUnsplitParent(const world::MatterView& before, const world::MatterView& current,
                                    world::SpaceBox region);
[[nodiscard]] PartitionGeometry checkPartitionGeometry(const world::MatterView& before, const world::MatterView& after,
                                                       std::span<const world::SpaceBox> expectedRegions);
} // namespace derivean::engine::test::spatialAccuracy::refinementControl
