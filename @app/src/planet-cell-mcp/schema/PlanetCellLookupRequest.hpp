#pragma once

#include "world-voxel/schema/VoxelProbe.hpp"

#include <cstdint>
#include <optional>

namespace derivean::application {

struct PlanetCellLookupRequest {
    std::optional<std::uint32_t> cellIndex{};
    std::optional<double> latitudeDegrees{};
    std::optional<double> longitudeDegrees{};
    std::optional<double> depthMeters{};
    unsigned horizontalRefinements{};
    unsigned depthRefinements{};
    world::VoxelProbe voxel{};
    std::optional<std::uint64_t> historyPortionIdentifier{};
};

} // namespace derivean::application
