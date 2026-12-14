#pragma once
#include "matter/schema/MaterialFields.hpp"
#include <memory>

namespace derivean::simulation::gravity {
// Retain the exact source object. Distinct candidates can have the same revision number.
struct GravityField {
    const std::shared_ptr<const world::MaterialFields> fields;
    const std::vector<double> massesKilograms;
};

using GravityView = std::shared_ptr<const GravityField>;
} // namespace derivean::simulation::gravity
