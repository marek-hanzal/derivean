#pragma once
#include <memory>

namespace derivean::render {
struct VoxelTerrain;
}

namespace derivean::application {
struct LocalTerrainAppearance {
    std::shared_ptr<const render::VoxelTerrain> terrain;
    double milliseconds;
};
} // namespace derivean::application
