#pragma once
#include "voxel-render/schema/FlightTriangle.hpp"
#include <memory>
#include <vector>

namespace derivean::engine::terrainDetail {
struct Region;
}

namespace derivean::render {
struct FlightRegion {
    std::shared_ptr<const engine::terrainDetail::Region> source;
    std::vector<FlightTriangle> triangles;
};
} // namespace derivean::render
