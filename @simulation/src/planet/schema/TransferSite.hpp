#pragma once
#include "world-voxel/schema/VoxelProbe.hpp"
#include <cstdint>

namespace derivean::simulation::planet {
struct TransferSite {
    std::uint32_t cellIndex{};
    double depthMeters{};
    world::VoxelProbe voxel{};
};
} // namespace derivean::simulation::planet
