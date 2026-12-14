#pragma once
#include "matter/schema/MaterialFields.hpp"
#include "surface-height/schema/SurfaceCrossing.hpp"
#include <memory>

namespace derivean::world {
struct SurfaceRayReading {
    std::shared_ptr<const MaterialFields> fields;
    std::vector<SurfaceCrossing> crossings;
};
} // namespace derivean::world
