#pragma once

#include "spatial-index/fn/SpatialIndex.hpp"

#include <cstddef>

namespace derivean::application::test::voxelTerrain {

inline constexpr std::size_t subdivisionOwnersPerBox = 6;

struct SubdivisionMatter {
    world::MatterView original;
    world::MatterView divided;
    world::MatterView heated;
};

struct RestoredSubdivisionMatter {
    world::MatterView matter;
    std::size_t archiveBytes;
};

[[nodiscard]] SubdivisionMatter makeSubdivisionMatter();
[[nodiscard]] RestoredSubdivisionMatter restoreSubdivisionMatter(const world::MatterView& source);

} // namespace derivean::application::test::voxelTerrain
