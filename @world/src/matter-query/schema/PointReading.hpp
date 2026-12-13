#pragma once
#include "matter/schema/MaterialFields.hpp"
#include "matter/schema/PointProperties.hpp"
#include <memory>
#include <optional>

namespace derivean::world {
struct PointReading {
    std::shared_ptr<const MaterialFields> fields;
    std::optional<PointProperties> material;
};
} // namespace derivean::world
