#pragma once
#include "material-geometry/schema/ExactPosition.hpp"
#include "matter-contact/schema/MatterContactPatch.hpp"
#include "matter/schema/MaterialFields.hpp"
#include <cstdint>
#include <memory>
#include <vector>

namespace derivean::world {
struct MatterContactReading {
    std::shared_ptr<const MaterialFields> fields;
    std::uint32_t point;
    std::vector<MatterContactPatch> patches;
    // Retained by the exact read in patch order, with the same outward winding as the rounded polygons.
    std::vector<ExactPosition> exactCentroidsMeters{};
    std::vector<std::vector<ExactPosition>> exactPolygonsMeters{};
};
} // namespace derivean::world
