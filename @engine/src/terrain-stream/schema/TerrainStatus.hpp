#pragma once
#include "terrain-stream/schema/TerrainFrame.hpp"

namespace derivean::engine::terrainStream {
struct TerrainStatus {
    std::shared_ptr<const TerrainFrame> frame;
    bool pending = false;
    std::string error;
};
} // namespace derivean::engine::terrainStream
