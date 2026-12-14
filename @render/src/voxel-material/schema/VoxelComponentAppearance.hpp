#pragma once
#include "voxel-material/schema/VoxelPhaseAppearance.hpp"
#include <cstdint>

namespace derivean::render {
struct VoxelComponentAppearance {
    std::uint32_t component;
    VoxelPhaseAppearance solid;
    VoxelPhaseAppearance liquid;
};
} // namespace derivean::render
