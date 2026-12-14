#pragma once
#include "matter/schema/MaterialFields.hpp"
#include "section/schema/SurfaceTriangle.hpp"
#include <memory>

namespace derivean::render {
struct ThermalBoundary {
    std::shared_ptr<const world::MaterialFields> fields;
    std::vector<SurfaceTriangle> triangles;
};
} // namespace derivean::render
