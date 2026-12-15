#pragma once
#include "planet-run/schema/Revision.hpp"
#include "terrain-light/schema/LightSurface.hpp"
#include "voxel-render/schema/FlightPage.hpp"
#include "voxel-render/schema/FlightRegion.hpp"

namespace derivean::engine::planetRun {
class MaterialColumn;
}

namespace derivean::engine::voxelGrid {
struct Geometry;
}

namespace derivean::render {
struct FlightInterfaces;

struct FlightTerrain {
    engine::planetRun::Revision revision;
    std::vector<std::shared_ptr<const FlightRegion>> regions;
    std::shared_ptr<const FlightInterfaces> interfaces;
    std::shared_ptr<const std::vector<LightSurface>> lightSurfaces;
    std::shared_ptr<const VoxelTerrain> native;
    std::vector<FlightPage> pages;
    std::weak_ptr<const engine::planetRun::MaterialColumn> nativeMaterial;
    std::vector<std::weak_ptr<const engine::voxelGrid::Geometry>> nativeGeometry;
};
} // namespace derivean::render
