#pragma once
#include "matter/schema/MaterialFields.hpp"
#include "surface-ray/schema/SurfaceTraceCrossing.hpp"
#include <memory>
#include <vector>

namespace derivean::world {
struct SurfaceTraceRayReading {
    std::shared_ptr<const MaterialFields> fields;
    std::vector<SurfaceTraceCrossing> crossings;
};
} // namespace derivean::world
