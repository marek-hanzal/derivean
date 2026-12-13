#pragma once
#include "matter/schema/MaterialFields.hpp"
#include "spatial-index/schema/SpatialEntry.hpp"
#include "spatial-index/schema/SpatialLayout.hpp"
#include <memory>

namespace derivean::world {
struct MatterSnapshot {
    std::shared_ptr<const MaterialFields> fields;
    SpatialLayout layout;
    std::vector<SpatialEntry> entries;
};
} // namespace derivean::world
