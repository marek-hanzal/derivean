#pragma once
#include "planet-run/schema/Revision.hpp"
#include "voxel-render/schema/FlightRegion.hpp"
#include "voxel-render/schema/VoxelTerrain.hpp"

namespace derivean::render {
struct FlightTerrain {
    engine::planetRun::Revision revision;
    std::vector<std::shared_ptr<const FlightRegion>> regions;
    std::shared_ptr<const VoxelTerrain> native;
};
} // namespace derivean::render
