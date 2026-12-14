#pragma once
#include "matter/schema/MaterialFields.hpp"
#include <memory>

namespace derivean::world {
struct SurfaceReference {
    Vector3Double centerOfMassMeters;
    double radiusMeters;
    std::shared_ptr<const MaterialFields> fields;
};
} // namespace derivean::world
