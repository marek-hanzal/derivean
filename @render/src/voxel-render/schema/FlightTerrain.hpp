#pragma once
#include "planet-run/schema/Revision.hpp"
#include "voxel-render/schema/FlightPage.hpp"
#include "voxel-render/schema/FlightRegion.hpp"

namespace derivean::render {
struct FlightTerrain {
    engine::planetRun::Revision revision;
    std::vector<std::shared_ptr<const FlightRegion>> regions;
    std::shared_ptr<const VoxelTerrain> native;
    std::vector<FlightPage> pages;
};
} // namespace derivean::render
